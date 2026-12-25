'''Tests of the UMA optimization interface (mace/_uma.py) and of the GUI
driver (mace/gui/_driver.py). The UMA model itself is not used: it needs
fairchem-core, a download and a licence; an ASE calculator with a
harmonic potential takes its place. Needs ase.'''

import json

import numpy as np
import pytest

ase = pytest.importorskip('ase')
from ase.calculators.calculator import Calculator, all_changes

import mace
import mace.__main__ as cli
from mace import _uma
from mace.gui import _driver


class Harmonic(Calculator):
    '''E = k/2 |x - x_ref|^2; the reference is the first geometry seen
    (or the given one), moved by shift'''
    implemented_properties = ['energy', 'forces']

    def __init__(self, ref = None, shift = None, k = 5.0):
        super().__init__()
        self.ref, self.shift, self.k = ref, shift, k
        self.seen = []

    def calculate(self, atoms = None, properties = ('energy',), system_changes = all_changes):
        super().calculate(atoms, properties, system_changes)
        self.seen.append(dict(atoms.info))
        if self.ref is None or len(self.ref) != len(atoms):
            self.ref = atoms.get_positions().copy()
            if self.shift is not None:
                self.ref = self.ref + self.shift(self.ref)
        d = atoms.get_positions() - self.ref
        self.results = {'energy': 0.5 * self.k * float((d ** 2).sum()),
                        'forces': -self.k * d}


def noise(seed = 0, sigma = 0.08):
    rng = np.random.default_rng(seed)
    return lambda ref: rng.normal(0.0, sigma, ref.shape)


def complexes(smiles, geom, regime = 'CA', numConfs = 2):
    X = mace.ComplexFromMol(mace.MolFromSmiles(smiles), geom)
    Xs = X.GetStereomers(regime)
    for Y in Xs:
        Y.AddConformers(numConfs = numConfs)
    return Xs


CoA4X2 = '[NH3:1]->[Co+3](<-[NH3:2])(<-[NH3:3])(<-[Cl-:4])(<-[Cl-:5])<-[NH3:6]'


def test_atoms_charge_and_multiplicity():
    X = complexes(CoA4X2, 'OH')[0]
    atoms, idxs = _uma.ConformerToAtoms(X, 0)
    assert len(atoms) == X.mol3D.GetNumAtoms() == 19
    assert atoms.info == {'charge': 1, 'spin': 1}   # Co(III), d6, 120 electrons
    assert sorted(idxs) == list(range(19))
    assert atoms.get_chemical_symbols()[0] == 'Co'   # template numbering
    # odd electron count -> doublet
    Y = complexes('[NH3:1]->[Co+2](<-[NH3:2])(<-[NH3:3])(<-[Cl-:4])(<-[Cl-:5])<-[NH3:6]', 'OH')[0]
    assert _uma.DefaultMultiplicity(Y) == 2
    atoms, _ = _uma.ConformerToAtoms(Y, 0, charge = 0, multiplicity = 4)
    assert atoms.info == {'charge': 0, 'spin': 4}


def test_optimize_writes_back_and_keeps_original():
    X = complexes(CoA4X2, 'OH')[0]
    before, _ = _uma.ConformerToAtoms(X, 0)
    calc = Harmonic(shift = noise())
    res = _uma.OptimizeConformer(X, 0, calculator = calc, fmax = 0.01)
    assert res['converged'] and res['E'] < 1e-6 < res['E_start']
    assert 0.05 < res['rmsd'] < 0.3
    assert res['lost_donors'] == [] and res['iupac_verified'] is True
    assert calc.seen[0] == {'charge': 1, 'spin': 1}
    # the copy has the optimized geometry, the original is unchanged
    after, _ = _uma.ConformerToAtoms(res['complex'], 0)
    assert np.allclose(after.get_positions(), calc.ref, atol = 1e-3)
    assert np.allclose(_uma.ConformerToAtoms(X, 0)[0].get_positions(), before.get_positions())
    assert res['complex'].GetNumConformers() == X.GetNumConformers()
    info = json.loads(res['xyz'].splitlines()[1])
    assert info['uma']['converged'] is True and info['uma']['charge'] == 1


def test_lost_donor_and_changed_configuration_are_reported():
    X = complexes(CoA4X2, 'OH')[0]
    atoms, idxs = _uma.ConformerToAtoms(X, 0)
    pos = atoms.get_positions()
    # donor atoms are output atoms 1..6; pull atom 1 away from Co
    target = pos.copy()
    v = pos[1] - pos[0]
    target[1] = pos[0] + 2.0 * v
    res = _uma.OptimizeConformer(X, 0, calculator = Harmonic(ref = target), fmax = 0.01)
    assert res['lost_donors'] == [1]
    # swap two donor atoms with their hydrogens -> trans/cis changes
    trans = complexes(CoA4X2, 'OH')
    descriptors = {Y.GetIUPACDescriptor()['descriptor'] for Y in trans}
    assert len(descriptors) == 2
    for Y in trans:
        atoms, idxs = _uma.ConformerToAtoms(Y, 0)
        sym = atoms.get_chemical_symbols()
        pos = atoms.get_positions()
        cl = [i for i in range(1, 7) if sym[i] == 'Cl']
        n = [i for i in range(1, 7) if sym[i] == 'N']
        # move one Cl to the position of an N atom that is cis to the other Cl
        # and the N atom (without hydrogens, fine for the check) to the Cl position
        a = cl[0]
        b = min(n, key = lambda j: abs(np.dot(pos[j] - pos[0], pos[cl[1]] - pos[0])))
        if np.dot(pos[cl[0]] - pos[0], pos[cl[1]] - pos[0]) > 0:   # cis: make trans
            b = max(n, key = lambda j: -np.dot(pos[j] - pos[0], pos[cl[1]] - pos[0]))
        target = pos.copy()
        target[a], target[b] = pos[b], pos[a]
        res = _uma.OptimizeConformer(Y, 0, calculator = Harmonic(ref = target), fmax = 0.01)
        assert res['iupac_verified'] is False


def test_haptic_centroids_follow_rings():
    X = mace.ComplexFromLigands(['[*:1][C-]1C=CC=C1', '[*:1][C-]1C=CC=C1'], '[Fe+2]', 'SAN')
    Y = X.GetStereomers('CA')[0]
    Y.AddConformers(numConfs = 1)
    atoms, idxs = _uma.ConformerToAtoms(Y, 0)
    assert 'X' not in atoms.get_chemical_symbols() and len(atoms) == 21
    assert atoms.info['charge'] == 0 and atoms.info['spin'] == 1
    res = _uma.OptimizeConformer(Y, 0, calculator = Harmonic(shift = noise(1)), fmax = 0.01)
    Z = res['complex']
    conf = Z.mol3Dx.GetConformer(0)
    for c, ring in Z._haptic_ring_DAs.items():
        centre = np.mean([list(conf.GetAtomPosition(i)) for i in ring], axis = 0)
        assert np.allclose(list(conf.GetAtomPosition(c)), centre, atol = 1e-6)
    lines = res['xyz'].splitlines()
    assert int(lines[0]) == 23 and sum(l.startswith('X ') for l in lines[2:]) == 2


def test_missing_packages_are_reported(monkeypatch):
    monkeypatch.setattr(_uma, 'Available', lambda: (False, 'not installed: fairchem-core'))
    X = complexes(CoA4X2, 'OH')[0]
    with pytest.raises(_uma.UMAError, match = 'fairchem-core'):
        _uma.OptimizeConformer(X, 0)


def test_bad_arguments():
    X = complexes(CoA4X2, 'OH')[0]
    with pytest.raises(ValueError, match = 'optimizer'):
        _uma.OptimizeConformer(X, 0, calculator = Harmonic(), optimizer = 'Nope')
    with pytest.raises(ValueError, match = 'conformer'):
        _uma.OptimizeConformer(X, 99, calculator = Harmonic())


#%% GUI driver

def test_driver_runs_like_the_cli(tmp_path, monkeypatch):
    job = _driver.RunJob({'name': 'Co', 'geom': 'OH', 'complex': CoA4X2,
                          'regime': 'CA', 'num_confs': 2}, str(tmp_path))
    assert list(job.systems) == ['Co'] and len(job.systems['Co']) == 2
    assert len(job.isomers) == 2
    assert (tmp_path / 'Co_isomers.csv').exists()
    assert len(list((tmp_path / 'Co').glob('*.xyz'))) == 2
    assert 'Co: found 2 isomers' in job.log
    assert len(job.Selection('lowest')) == 2
    assert len(job.Selection('all')) == sum(r['n_confs'] for r in job.isomers)
    # UMA replaced by the harmonic calculator
    monkeypatch.setattr(_uma, 'GetUMACalculator', lambda *a, **k: Harmonic(shift = noise(2)))
    sel = job.Selection('lowest')
    res = _driver.OptimizeSelection(job, sel, fmax = 0.02)
    assert len(res) == 2 and all(r['converged'] for r in res)
    rows = _driver.UMARows(job)
    assert min(r['dE_kcal'] for r in rows) == 0.0
    assert all(r['shape_start'] == r['shape'] == 'OC-6' and r['shape_check'] == 'kept' for r in rows)
    assert (tmp_path / 'uma' / 'Co_uma.csv').exists()
    for r in rows:
        assert (tmp_path / r['file']).exists()
    # repeated optimization replaces the results
    _driver.OptimizeSelection(job, sel[:1], fmax = 0.02)
    assert len(job.uma) == 2
    data = _driver.ZipDirectory(str(tmp_path))
    assert data[:2] == b'PK'


def test_driver_input_errors(tmp_path):
    with pytest.raises(cli.MaceInputError, match = 'unreadable SMILES'):
        _driver.RunJob({'name': 'bad', 'geom': 'OH', 'complex': 'C1CC'}, str(tmp_path))
    with pytest.raises(cli.MaceInputError, match = 'Specify either'):
        _driver.RunJob({'name': 'bad', 'geom': 'OH'}, str(tmp_path))


def test_driver_substituents(tmp_path):
    job = _driver.RunJob({'name': 'subs', 'geom': 'SP', 'regime': 'none',
                          'complex': '[Cl-:1]->[Pt+2](<-[NH3:2])(<-[NH2:3][1*])<-[Cl-:4]',
                          'R1': ['Me', 'Et'], 'num_confs': 1}, str(tmp_path),
                         substituents = 'Me: "C*"\nEt: "CC*"\n')
    assert sorted(job.systems) == ['subs_Et', 'subs_Me']
