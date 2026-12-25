"""3D embedding of small complexes.

With RDKit 2026.09 the distance bounds that RDKit generates for atom pairs on
different sides of the central atom (for example, O of one carbonyl and C of
another one) contradicted the geometry template: the bounds matrix was
inconsistent and M(CO)n complexes could not be embedded at all.
"""

import numpy as np
import pytest
from rdkit import DistanceGeometry as DG

from mace import ComplexFromLigands


CO = '[C-:1]#[O+]'

CASES = [
    ('Cr(CO)6', [CO]*6, '[Cr]', 'OH'),
    ('Fe(CO)5 TBP', [CO]*5, '[Fe]', 'TBP'),
    ('Fe(CO)5 SPY', [CO]*5, '[Fe]', 'SPY'),
    ('Ru(CO)4Cl2', [CO]*4 + ['[Cl-:1]']*2, '[Ru+2]', 'OH'),
]


def _stereomers(ligands, CA, geom):
    return ComplexFromLigands(ligands, CA, geom).GetStereomers(regime = 'CA')


@pytest.mark.parametrize('name, ligands, CA, geom', CASES, ids = [_[0] for _ in CASES])
def test_bounds_matrix_is_consistent(name, ligands, CA, geom):
    for X in _stereomers(ligands, CA, geom):
        X._SetEmbedding()
        bounds = np.array(X._boundsMatrix)
        n = len(bounds)
        for i in range(n - 1):
            for j in range(i + 1, n):
                assert bounds[j][i] <= bounds[i][j] + 1e-6
        assert DG.DoTriangleSmoothing(bounds)


@pytest.mark.parametrize('name, ligands, CA, geom', CASES, ids = [_[0] for _ in CASES])
def test_small_complex_is_embedded(name, ligands, CA, geom):
    for X in _stereomers(ligands, CA, geom):
        assert X.AddConformer(randomSeed = 42, maxAttempts = 10) != -1


# --- five-coordinate central atoms without UFF parameters ----------------

FIVE = [
    ('[Fe+3]', 'TBP'), ('[Fe+3]', 'SPY'), ('[Fe+2]', 'TBP'),
    ('[Ru+2]', 'TBP'), ('[Ru+2]', 'SPY'), ('[Os+2]', 'TBP'), ('[Mn+2]', 'TBP'),
]


@pytest.mark.parametrize('CA, geom', FIVE, ids = [f'{_[0]} {_[1]}' for _ in FIVE])
def test_five_coordinate_chloride_is_embedded(CA, geom):
    '''RDKit's UFF stopped with "bad params pointer" for these centres'''
    X = _stereomers(['[Cl-:1]']*5, CA, geom)[0]
    assert X.AddConformer(randomSeed = 1, maxAttempts = 10) != -1


# --- short contacts ------------------------------------------------------

def test_short_contact_is_found():
    X = _stereomers(['[NH3:1]']*2 + ['[Cl-:1]']*2, '[Pt+2]', 'SP')[0]
    confId = X.AddConformer(randomSeed = 1)
    assert confId != -1
    assert X._FindShortContact(confId) is None
    # push a hydrogen of one ammonia into the other nitrogen
    conf = X.mol3Dx.GetConformer(confId)
    Ns = [a.GetIdx() for a in X.mol3Dx.GetAtoms() if a.GetSymbol() == 'N']
    H = [n.GetIdx() for n in X.mol3Dx.GetAtomWithIdx(Ns[0]).GetNeighbors()
         if n.GetSymbol() == 'H'][0]
    p = conf.GetAtomPosition(Ns[1])
    p.x += 0.8
    conf.SetAtomPosition(H, p)
    contact = X._FindShortContact(confId)
    assert contact is not None and contact.startswith('short contact')
    ok, reason = X._CheckConformerGeometry(confId, 0.0)
    assert not ok and reason == contact


def test_accepted_conformer_has_no_short_contact():
    X = _stereomers(['CC(C)[O-:1]']*4, '[Ti+4]', 'TET')[0]
    confId = X.AddConformer(randomSeed = 7, maxAttempts = 10)
    # with RDKit 2020.09 a hydrogen 0.74 A from Ti was accepted here
    if confId != -1:
        assert X._FindShortContact(confId) is None
