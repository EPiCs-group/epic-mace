'''Cp and arene rings: hydrogens, distances to the metal, constrained embedding;
description of the coordination sphere; time limit of the embedding'''

import time
from collections import Counter

import numpy as np
import pytest
from rdkit.Chem import rdDistGeom

from mace import Complex, ComplexFromLigands, ComplexFromXYZFile


Cp = '[*:1][C-]1C=CC=C1'
CO = '[C-:1]#[O+]'
HasCoordMap = hasattr(rdDistGeom.EmbedParameters(), 'SetCoordMap')
HasTimeout = hasattr(rdDistGeom.EmbedParameters(), 'timeout')


def _Generate(ligands, CA, geom, numbering = 'template', n = 1):
    X = ComplexFromLigands(ligands, CA, geom)
    X.numbering = numbering
    if X.err_init:
        X = X.GetStereomers('CA')[0]
    assert X.AddConformers(n, randomSeed = 1)
    
    return X


# hydrogens

@pytest.mark.parametrize('numbering', ['template', 'legacy'])
@pytest.mark.parametrize('ligands, CA, geom, n_H', [
    (['[*:1]c1ccccc1', '[Cl-:1]', '[Cl-:1]', '[NH3:1]'], '[Ru+2]', 'TET', 9),
    (['[*:1]C1=CC=CC=C1', '[Cl-:1]', '[Cl-:1]', '[NH3:1]'], '[Ru+2]', 'TET', 9),
    # the anchor between, and next to, substituted atoms
    (['[*:1]c1cc(C)ccc1C(C)C', '[Cl-:1]', '[Cl-:1]', '[NH3:1]'], '[Ru+2]', 'TET', 17),
    # the anchor has a substituent and no hydrogen to lose
    (['[*:1]C1(C)C=CC=C1', CO, CO, CO], '[Mn+]', 'TET', 7),
    (['[*:1]c1ccccc1', '[*:1]c1ccccc1'], '[Cr]', 'SAN', 12),
    ([Cp, '[*:1]c1ccccc1'], '[Fe+2]', 'SAN', 11),
    (['[*:1]C1=CC=C[CH-]1', CO, CO, CO], '[Mn+]', 'TET', 5),
])
def test_rings_keep_their_hydrogens(tmp_path, ligands, CA, geom, n_H, numbering):
    X = _Generate(ligands, CA, geom, numbering, n = 2)
    path = str(tmp_path / 'x.xyz')
    X.ToMultipleXYZ(path)
    Y = ComplexFromXYZFile(path)
    Y.numbering = numbering
    assert Y.IsEqual(X)
    assert Y.mol3D.GetNumAtoms() == X.mol3D.GetNumAtoms()
    for conf in X.mol3D.GetConformers():
        symbols, coords = X.GetOutputAtoms(conf.GetId())
        assert Counter(symbols)['H'] == n_H
        symbols2, coords2 = Y.GetOutputAtoms(conf.GetId())
        assert symbols == symbols2
        assert np.allclose(coords, coords2, atol = 5e-4)
        # every hydrogen has one bonded atom, and nothing else is too close
        hs = [i for i, s in enumerate(symbols) if s == 'H']
        real = [i for i, s in enumerate(symbols) if s != 'X']
        d = np.linalg.norm(coords[hs][:, None] - coords[real][None], axis = 2)
        d[d < 1e-6] = np.inf
        assert (np.sort(d, axis = 1)[:, 0] < 1.2).all()
        assert (np.sort(d, axis = 1)[:, 1] > 1.4).all()
    # what is read can be used further
    assert Y.AddConformer(randomSeed = 1) >= 0


def test_xyz_file_without_the_arene_hydrogen_is_read(tmp_path):
    '''Files of earlier versions'''
    X = _Generate(['[*:1]c1ccccc1', '[Cl-:1]', '[Cl-:1]', '[NH3:1]'], '[Ru+2]', 'TET')
    X._FindLostRingHydrogens = lambda: []
    path = str(tmp_path / 'x.xyz')
    X.ToXYZ(path, 0)
    Y = ComplexFromXYZFile(path)
    assert Y.IsEqual(X)
    assert Counter(Y.GetOutputAtoms(0)[0])['H'] == 9


# distances

@pytest.mark.parametrize('ligands, CA, geom, expected', [
    ([Cp, Cp], '[Fe+2]', 'SAN', 1.65),
    ([Cp, Cp], '[Ru+2]', 'SAN', 1.82),
    (['[*:1]c1ccccc1', '[*:1]c1ccccc1'], '[Cr]', 'SAN', 1.61),
    ([Cp, CO, CO, CO], '[Mn+]', 'TET', 1.77),
    (['[*:1]c1ccc(C)cc1C(C)C', '[Cl-:1]', '[Cl-:1]', 'C[P:1](C)C'], '[Ru+2]', 'TET', 1.705),
    ([Cp, Cp, '[Cl-:1]', '[Cl-:1]'], '[Zr+4]', 'TET', 2.20),
])
def test_metal_ring_distances(ligands, CA, geom, expected):
    '''Distances to the centroid in A; that of the Ru cymene complex is from
    doi 10.1107/S2414314621012591, the others are typical experimental values'''
    X = _Generate(ligands, CA, geom)
    pos = X.mol3Dx.GetConformer(0).GetPositions()
    for idx, ring in X._haptic_DAs.items():
        center = pos[ring].mean(axis = 0)
        assert np.linalg.norm(center - pos[X._idx_CA]) == pytest.approx(expected, abs = 0.09)
        # the ring is planar, and the dummy atom is its center
        assert np.linalg.norm(center - pos[idx]) < 0.05
        assert np.linalg.svd(pos[ring] - center)[1][-1] < 0.1


def test_ring_distance_can_be_set(monkeypatch):
    X = _Generate([Cp, Cp], '[Fe+2]', 'SAN')
    monkeypatch.setitem(Complex._HapticDist, 5, 2.10)
    assert X._GetHapticDistance(5) == 2.10
    X.profile = 'legacy_v06'
    assert X._GetHapticDistance(5) == 1.90
    assert X._GetHapticDistance(6) == 1.75


def test_ring_distance_of_a_metal_without_radius(monkeypatch):
    X = Complex('[Fe+2](<-[*:1][C-]1C=CC=C1)<-[*:2][C-]1C=CC=C1', 'SAN')
    monkeypatch.delitem(Complex._HapticRcov, 26)
    assert X._GetHapticDistance(5) == 1.90


# constrained embedding

@pytest.mark.skipif(not HasCoordMap, reason = 'needs EmbedParameters.SetCoordMap')
@pytest.mark.parametrize('engine', ['coordMap', 'boundsMatrix'])
def test_constrained_embedding_keeps_the_rings(engine):
    core = _Generate([Cp, Cp], '[Fe+2]', 'SAN')
    X = Complex('[Fe+2](<-[*:1][C-]1C(CC)=CC=C1)<-[*:2][C-]1C=CC=C1', 'SAN')
    flags = X.AddConstrainedConformers(core, numConfs = 5, maxAttempts = 100, engine = engine)
    assert flags == list(range(5))
    for flag in flags:
        assert X.mol3Dx.GetConformer(flag).GetDoubleProp('EmbedRMS') < 0.3


def test_misplaced_core_is_rejected(monkeypatch):
    core = Complex('[Pd+2](<-[Cl-:1])(<-[Cl-:2])(<-[PH3:3])<-[PH3:4]', 'SP')
    X = Complex('[Pd+2](<-[Cl-:1])(<-[Cl-:2])(<-[PH2:3]C)<-[PH3:4]', 'SP')
    assert core.AddConformer(randomSeed = 1) == 0
    assert X.AddConstrainedConformer(core) == 0
    monkeypatch.setattr(Complex, '_MaxCoreShift', -1.0)
    assert X.AddConstrainedConformer(core, maxAttempts = 3) == -1
    assert 'from its place' in X._last_embedding_failure
    assert X.GetNumConformers() == X.mol3Dx.GetNumConformers() == 0


# coordination sphere

@pytest.mark.parametrize('numbering', ['template', 'legacy'])
def test_coordination(tmp_path, numbering):
    X = _Generate(['[*:1]c1ccc(C)cc1', '[Cl-:1]', 'c1cc[n:1]c(c1)-c1cccc[n:1]1'],
                  '[Ru+2]', 'TET', numbering)
    X.ToXYZ(str(tmp_path / 'x.xyz'), 0)
    Y = ComplexFromXYZFile(str(tmp_path / 'x.xyz'))
    Y.numbering = numbering
    C = X.GetCoordination()
    assert Y.GetCoordination() == C
    symbols, coords = X.GetOutputAtoms(0)
    assert symbols[C['central_atom']] == 'Ru'
    assert C['charge'] == 1 and C['geometry'] == 'TET'
    assert sorted(site['hapticity'] for site in C['sites']) == [1, 1, 1, 6]
    assert sorted(site['position'] for site in C['sites']) == [1, 2, 3, 4]
    assert sorted(len(ligand['sites']) for ligand in C['ligands']) == [1, 1, 2]
    assert sorted(ligand['charge'] for ligand in C['ligands']) == [-1, 0, 0]
    for i, site in enumerate(C['sites']):
        ligand = C['ligands'][site['ligand']]
        assert i in ligand['sites'] and set(site['atoms']) <= set(ligand['atoms'])
        if site['hapticity'] == 6:
            assert symbols[site['centroid']] == 'X'
            assert [symbols[k] for k in site['atoms']] == ['C']*6
            assert np.allclose(coords[site['atoms']].mean(axis = 0), coords[site['centroid']], atol = 0.05)
            # toluene with all its hydrogens
            assert Counter(symbols[k] for k in ligand['atoms']) == {'C': 7, 'H': 8}
        else:
            assert site['centroid'] is None
            assert symbols[site['atoms'][0]] in ('Cl', 'N')
    # each atom belongs to one ligand
    numbers = [C['central_atom']] + [k for lig in C['ligands'] for k in lig['atoms'] + lig['centroids']]
    assert sorted(numbers) == list(range(len(symbols)))


def test_coordination_needs_no_conformer():
    C = ComplexFromLigands(['[NH2:1]CC[NH2:1]']*3, '[Co+3]', 'OH').GetStereomers()[0].GetCoordination()
    assert [len(ligand['sites']) for ligand in C['ligands']] == [2, 2, 2]
    assert C['charge'] == 3


# time limit

def _HardStereomers():
    '''Mn(iPr-PNP)(H)(CO)2: without a limit, the search for a conformer of two
    of the seven stereomers takes minutes'''
    X = ComplexFromLigands(['CC(C)[P:1](C(C)C)CC[NH:1]CC[P:1](C(C)C)C(C)C', '[H-:1]', CO, CO],
                           '[Mn+]', 'OH')
    X.maxEmbedTime = 1
    
    return X.GetStereomers('all')


@pytest.mark.skipif(not HasTimeout, reason = 'needs EmbedParameters.timeout')
def test_time_limit():
    Xs = _HardStereomers()
    assert len(Xs) == 7
    t0 = time.monotonic()
    found = [bool(X.AddConformers(3, randomSeed = 1)) for X in Xs]
    assert time.monotonic() - t0 < 20
    assert found.count(True) == 5
    for X, ok in zip(Xs, found):
        if not ok:
            assert X._last_embedding_failure == 'time limit of 1 s reached'
            assert X.GetNumConformers() == 0


def test_time_limit_does_not_change_the_result():
    coords = []
    for limit in (0, 100):
        X = Complex('[Pd+2](<-[Cl-:1])(<-[Cl-:2])(<-[PH2:3]CC)<-[PH2:4]CC', 'SP')
        X.maxEmbedTime = limit
        assert X.AddConformer(randomSeed = 1) == 0
        coords.append(X.GetOutputAtoms(0)[1])
    assert np.allclose(*coords)


def test_bad_time_limit():
    X = Complex('[Pd+2](<-[Cl-:1])(<-[Cl-:2])(<-[PH3:3])<-[PH3:4]', 'SP')
    X.maxEmbedTime = -1
    with pytest.raises(ValueError, match = 'maxEmbedTime'):
        X.AddConformer()
