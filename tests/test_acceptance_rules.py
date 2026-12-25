"""Tests of the acceptance and classification rules described in
docs/source/parameters.rst, and of the "legacy_v06" profile.
"""

import pytest

from mace import Complex, ComplexFromLigands


CP_MN = '[Mn+](<-[C-:2]#[O+])(<-[C-:3]#[O+])(<-[C-:4]#[O+])<-[*:1][C-]1C=CC=C1'
CISPLATIN = '[NH3:1]->[Pt+2](<-[NH3:2])(<-[Cl-:3])<-[Cl-:4]'
CO = '[C-:1]#[O+]'


@pytest.fixture
def legacy_profile():
    '''Switches the whole package to the behaviour of version 0.6 for one test'''
    Complex.profile = 'legacy_v06'
    yield
    Complex.profile = 'default'


def _allyl_complex(allyl):
    return ComplexFromLigands(
        [allyl, '[H-:2]', '[P:3](C)(C)C', '[P:4](C)(C)C', '[C-:5]#[O+]', '[C-:6]#[O+]'],
        '[Ni+2]', 'OH')


def _heavy_neighbours(X, idx):
    return sum(1 for n in X.mol3Dx.GetAtomWithIdx(idx).GetNeighbors() if n.GetAtomicNum() > 1)


# --- profile -------------------------------------------------------------------

def test_unknown_profile_is_refused():
    X = Complex(CISPLATIN, 'SP')
    X.profile = 'no_such_profile'
    with pytest.raises(ValueError, match = 'Unknown profile'):
        X.AddConformer(randomSeed = 1)


def test_stereomers_inherit_the_profile_of_the_object():
    X = ComplexFromLigands(['[NH3:1]', '[NH3:1]', '[Cl-:1]', '[Cl-:1]'], '[Pt+2]', 'SP')
    X.profile = 'legacy_v06'
    assert all(s.profile == 'legacy_v06' for s in X.GetStereomers())
    assert Complex.profile == 'default'


# --- checks for complexes with a haptic ligand --------------------

def test_non_finite_energy_rejects_haptic_complex():
    X = Complex(CP_MN, 'OH')
    assert X.AddConformer(randomSeed = 3) >= 0
    ok, reason = X._CheckConformerGeometry(0, float('nan'))
    assert not ok and 'energy' in reason
    ok, reason = X._CheckConformerGeometry(0, 2.0e6)
    assert not ok and 'energy' in reason


def test_classical_donor_limits_apply_in_haptic_complex():
    X = Complex(CP_MN, 'OH')
    cid = X.AddConformer(randomSeed = 3)
    assert cid >= 0
    energy = X.GetConfEnergy(cid)
    assert X._CheckConformerGeometry(cid, energy) == (True, None)
    conf = X.mol3Dx.GetConformer(cid)
    # move one carbonyl carbon to 0.6 A from the metal
    carbon = next(idx for idx in X._DAs if idx not in X._haptic_DAs)
    ca = conf.GetAtomPosition(X._idx_CA)
    pos = conf.GetAtomPosition(carbon)
    direction = pos - ca
    direction.Normalize()
    conf.SetAtomPosition(carbon, ca + direction * 0.6)
    ok, reason = X._CheckConformerGeometry(cid, energy)
    assert not ok and 'C-CA distance' in reason


def test_centroid_distance_is_not_checked_here():
    X = Complex(CP_MN, 'OH')
    cid = X.AddConformer(randomSeed = 3)
    conf = X.mol3Dx.GetConformer(cid)
    centroid = next(iter(X._haptic_DAs))
    ca = conf.GetAtomPosition(X._idx_CA)
    direction = conf.GetAtomPosition(centroid) - ca
    direction.Normalize()
    conf.SetAtomPosition(centroid, ca + direction * 0.3)
    assert X._CheckConformerGeometry(cid, X.GetConfEnergy(cid)) == (True, None)


def test_legacy_profile_skips_checks_for_haptic_complex(legacy_profile):
    X = Complex(CP_MN, 'OH')
    assert X.AddConformer(randomSeed = 3) >= 0
    assert X._CheckConformerGeometry(0, float('nan')) == (True, None)


# --- convergence ----------------------------------------------------------

class _NeverConverged:
    '''Force field stand-in that reports a non-converged minimisation'''
    def __init__(self, ff):
        self._ff = ff
    def Minimize(self, maxIts = 1000):
        self._ff.Minimize(maxIts = maxIts)
        return 1
    def __getattr__(self, name):
        return getattr(self._ff, name)


def _force_non_convergence(monkeypatch, X):
    original = X._SetForceField
    def set_force_field(confId):
        original(confId)
        X._ff = _NeverConverged(X._ff)
    monkeypatch.setattr(X, '_SetForceField', set_force_field)


def test_non_converged_minimisation_rejects(monkeypatch):
    X = Complex(CISPLATIN, 'SP')
    _force_non_convergence(monkeypatch, X)
    # seed 1 gives an accepted conformer in one attempt without the stand-in
    assert X.AddConformer(maxAttempts = 1, randomSeed = 1) == -1
    assert X._last_embedding_failure == 'force-field minimisation did not converge'
    assert X.GetNumConformers() == 0


def test_legacy_profile_accepts_non_converged_minimisation(monkeypatch, legacy_profile):
    X = Complex(CISPLATIN, 'SP')
    _force_non_convergence(monkeypatch, X)
    cid = X.AddConformer(maxAttempts = 1, randomSeed = 1)
    assert cid >= 0
    assert X.mol3D.GetConformer(cid).GetIntProp('MinimizeStatus') == 1


def test_converged_minimisation_is_accepted_and_recorded():
    X = Complex(CISPLATIN, 'SP')
    cid = X.AddConformer(randomSeed = 1)
    assert cid >= 0
    assert X.mol3D.GetConformer(cid).GetIntProp('MinimizeStatus') == 0


# --- mer rule --------------------------------------------------------------

def _mer_pairs_without_ring_perception(monkeypatch, X):
    '''Mer-rule pairs when RDKit reports no ring through the central atom'''
    import mace._complex_object as module
    monkeypatch.setattr(module.Chem, 'GetSymmSSSR', lambda mol: [])
    return X._FindMerOnly()


def _terpy_complex():
    terpy = 'c1cc[n:1]c(c1)-c1cccc([n:2]1)-c1cccc[n:3]1'
    return ComplexFromLigands([terpy, '[Cl-:4]', '[Cl-:5]', '[Cl-:6]'], '[Ru+3]', 'OH')


def test_mer_rule_does_not_depend_on_ring_perception(monkeypatch):
    X = _terpy_complex()
    expected = {tuple(sorted(pair)) for pair in X._FindMerOnly()}
    assert len(expected) == 1          # the two outer N of terpy must be trans
    found = {tuple(sorted(pair)) for pair in _mer_pairs_without_ring_perception(monkeypatch, X)}
    assert found == expected


def test_legacy_mer_rule_depends_on_ring_perception(monkeypatch, legacy_profile):
    X = _terpy_complex()
    assert _mer_pairs_without_ring_perception(monkeypatch, X) == []


def test_flexible_pincer_is_not_restricted():
    X = ComplexFromLigands(['CC[S:1]CC[NH:2]CC[S:3]CC', '[Cl-:4]', '[Cl-:5]', '[Cl-:6]'],
                           '[Ru+3]', 'OH')
    assert X._FindMerOnly() == []


# --- central carbon of an allyl ----------------------------------------------

@pytest.mark.parametrize('allyl, central_heavy_neighbours', [
    ('[*:1]([CH2])([CH])[CH2]', 0),          # allyl
    ('[*:1]([CH2])([C]C)[CH2]', 1),          # 2-methylallyl
    ('[*:1]([CH2])([CH])[C](C)C', 0),        # 1,1-dimethylallyl
    ('[*:1]([CH2])([CH])[CH]C', 0),          # 1-methylallyl
])
def test_allyl_central_carbon(allyl, central_heavy_neighbours):
    X = _allyl_complex(allyl)
    X._SetEmbedding()
    (centroid, haptic), = X._haptic_DAs.items()
    central = X._GetAllylCentral(centroid, haptic)
    hydrogens = {h: sum(1 for n in X.mol3Dx.GetAtomWithIdx(h).GetNeighbors()
                        if n.GetAtomicNum() == 1) for h in haptic}
    # the central carbon has one substituent in total, the terminal ones two
    # (the centroid dummy has atomic number 0 and is not counted)
    substituents = {h: hydrogens[h] + _heavy_neighbours(X, h) for h in haptic}
    assert substituents[central] == 1
    assert sorted(substituents.values()) == [1, 2, 2]
    assert _heavy_neighbours(X, central) == central_heavy_neighbours


def test_allyl_legacy_rule_takes_fewest_hydrogens(legacy_profile):
    X = _allyl_complex('[*:1]([CH2])([CH])[C](C)C')
    X._SetEmbedding()
    (centroid, haptic), = X._haptic_DAs.items()
    central = X._GetAllylCentral(centroid, haptic)
    assert _heavy_neighbours(X, central) == 2          # the CMe2 terminus (wrong)


def test_ambiguous_allyl_is_refused():
    X = _allyl_complex('[*:1]([CH2])([CH2])[CH2]')
    with pytest.raises(ValueError, match = 'central carbon'):
        X._SetEmbedding()


# --- eta2 ligand type ------------------------------------------------------------

def test_eta2_kinds():
    X = ComplexFromLigands(['[Cl-:1]', '[Cl-:2]', '[NH3:3]', '[*:4]([CH2])[CH2]'], '[Pt+2]', 'SP')
    X._SetEmbedding()
    assert X._GetEta2Kind(next(iter(X._haptic_DAs.values()))) == 'CC'
    X = Complex('[W](<-[C-:2]#[O+])(<-[C-:3]#[O+])(<-[C-:4]#[O+])(<-[C-:5]#[O+])'
                '(<-[C-:6]#[O+])<-[*:1]([H])[H]', 'OH')
    X._SetEmbedding()
    assert X._GetEta2Kind(next(iter(X._haptic_DAs.values()))) == 'H2'


ETA2_CH2O = ['[Cl-:1]', '[Cl-:2]', '[NH3:3]', '[*:4]([CH2])[O]']


def test_other_eta2_pair_is_refused():
    X = ComplexFromLigands(ETA2_CH2O, '[Pt+2]', 'SP')
    with pytest.raises(ValueError, match = 'Unsupported eta2 ligand'):
        X.AddConformer(randomSeed = 1)


def test_legacy_profile_gives_other_eta2_pair_the_alkene_model(legacy_profile):
    X = ComplexFromLigands(ETA2_CH2O, '[Pt+2]', 'SP')
    X._SetEmbedding()
    assert X._GetEta2Kind(next(iter(X._haptic_DAs.values()))) == 'CC'
