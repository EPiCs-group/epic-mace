'''Tests of the continuous shape measures (mace/_shape.py) and of the shape
check of the UMA optimization (mace/_uma.py)'''

import json

import numpy as np
import pytest

import mace
from mace import _shape


def rotation(seed):
    q, r = np.linalg.qr(np.random.default_rng(seed).normal(size = (3, 3)))
    q = q * np.sign(np.diag(r))
    return q if np.linalg.det(q) > 0 else -q


def berry(t):
    '''Trigonal bipyramid (t = 0) to square pyramid with the metal above the
    base (t = 1): the equatorial angle and the axial angle move linearly'''
    ax = np.radians(90 + t * (104.4775 - 90))
    eq = np.radians(120 - t * (120 - 104.4775))
    return np.array([[0, 0, 1],
                     [np.sin(eq), 0, np.cos(eq)], [-np.sin(eq), 0, np.cos(eq)],
                     [0, np.sin(ax), np.cos(ax)], [0, -np.sin(ax), np.cos(ax)]])


#%% Measures

@pytest.mark.parametrize('name', sorted(_shape.Shapes))
def test_ideal_shapes(name):
    '''0 for the ideal shape in any orientation, size, handedness and
    numbering of the donors'''
    cls, ref = _shape.Shapes[name]
    rng = np.random.default_rng(1)
    for k in range(3):
        vecs = 2.1 * rng.permutation(ref) @ rotation(k)
        for v in (vecs, -vecs):
            res = _shape.Describe(v)
            assert res['shape'] == name and res['class'] == cls and res['cn'] == len(ref)
            assert res['cshm'] < 1e-9 < 1 < res['margin']


# values of cosymlib 0.12.1 (the SHAPE code), central_atom = 1
@pytest.mark.parametrize('name, other, value', [
    ('OC-6', 'TPR-6', 16.7368), ('SP-4', 'T-4', 33.3333), ('SP-4', 'SS-4', 19.0496),
    ('T-4', 'SS-4', 9.7904), ('TBPY-5', 'SPY-5', 5.3838), ('TBPY-5', 'vOC-5', 7.3422),
    ('vOC-5', 'SPY-5', 1.7408), ('TP-3', 'mvOC-3', 9.5260), ('L-2', 'vOC-2', 25.0000)])
def test_reference_values(name, other, value):
    ref = {k: _shape.ShapeMeasures(v) for k, (_, v) in _shape.Shapes.items()}
    assert ref[name][other] == pytest.approx(value, abs = 1e-3)
    assert ref[other][name] == pytest.approx(value, abs = 1e-3)


def test_distorted_reference_values():
    '''An octahedron with unequal bonds and a tetragonally bent base, compared
    with cosymlib 0.12.1'''
    vecs = [[2.4, 0.1, 0], [-2.3, 0.3, 0.2], [0, 2.0, 0.4], [0.2, -1.9, 0.5], [0, 0.1, 1.6], [0.3, 0, -2.2]]
    res = _shape.ShapeMeasures(vecs)
    assert list(res) == ['OC-6', 'TPR-6']
    assert [res['OC-6'], res['TPR-6']] == pytest.approx([3.6519, 14.5616], abs = 1e-3)


def test_no_reference_shapes():
    assert _shape.ShapeMeasures([[0, 0, 2.0]]) == {}
    assert _shape.Describe(np.zeros((0, 3))) is None
    assert _shape.Describe(np.random.default_rng(0).normal(size = (7, 3))) is None


#%% Comparison

def test_compare_along_berry_path():
    start = _shape.Describe(berry(0))
    checks = [_shape.CompareShapes(start, _shape.Describe(berry(t))) for t in np.linspace(0, 1, 21)]
    # kept, then boundary, then changed, without going back
    assert [c for i, c in enumerate(checks) if i == 0 or c != checks[i - 1]] == \
           ['kept', 'boundary', 'changed']
    # a structure that starts between the shapes and stays there is not flagged
    mid = min((_shape.Describe(berry(t)) for t in np.linspace(0, 1, 101)), key = lambda x: x['margin'])
    assert mid['margin'] < 0.2
    assert _shape.CompareShapes(mid, mid) == 'kept'


def test_compare_other_cases():
    shape = lambda name: _shape.Describe(_shape.Shapes[name][1])
    assert _shape.CompareShapes(shape('SP-4'), shape('T-4')) == 'changed'
    assert _shape.CompareShapes(shape('OC-6'), shape('TPR-6')) == 'changed'
    # the metal moves out of the base of the pyramid
    assert _shape.CompareShapes(shape('vOC-5'), shape('SPY-5')) == 'kept'
    assert _shape.CompareShapes(shape('OC-6'), shape('vOC-5')) is None
    assert _shape.CompareShapes(None, shape('vOC-5')) is None
    # all donors on one side of the metal
    vecs = _shape.Shapes['OC-6'][1] + np.array([0, 0, 1.4])
    res = _shape.Describe(vecs)
    assert res['cshm'] >= _shape.IrregularLimit
    assert _shape.CompareShapes(shape('OC-6'), res) == 'irregular'


#%% Conformers

@pytest.mark.parametrize('ligands, CA, geom, shape', [
    (['[Cl-:1]'] * 4, '[Zn+2]', 'TET', 'T-4'),
    (['[Cl-:1]'] * 2 + ['[NH3:1]'] * 2, '[Pt+2]', 'SP', 'SP-4'),
    (['[C-:1]#[O+]'] * 5, '[Fe]', 'TBP', 'TBPY-5'),
    (['[C-:1]#[O+]'] * 5, '[Fe]', 'SPY', 'vOC-5'),
    (['[NH2:1]CC[NH2:1]'] * 3, '[Co+3]', 'OH', 'OC-6')])
def test_conformers_have_the_requested_shape(ligands, CA, geom, shape):
    X = mace.ComplexFromLigands(ligands, CA, geom).GetStereomers('CA')[0]
    X.AddConformers(numConfs = 1)
    res = _shape.ConformerShape(X)
    assert res['shape'] == shape and res['cshm'] < 1


#%% UMA optimization with another calculator

def optimize(X, move):
    '''Optimization that ends in the geometry move(symbols, positions, donors),
    where donors are the output numbers of the donor atoms'''
    pytest.importorskip('ase')
    from mace import _uma
    from tests.test_uma import Harmonic
    atoms, idxs = _uma.ConformerToAtoms(X, 0)
    donors = [idxs.index(i) for i in X._DAs if i in idxs]
    target = move(atoms.get_chemical_symbols(), atoms.get_positions().copy(), donors)
    return _uma.OptimizeConformer(X, 0, calculator = Harmonic(ref = target), fmax = 0.001)


def test_optimization_changes_the_polyhedron():
    X = mace.ComplexFromLigands(['[Cl-:1]'] * 5, '[Cu+2]', 'TBP').GetStereomers('CA')[0]
    X.AddConformers(numConfs = 1)
    def to(vecs):
        def move(symbols, pos, donors):
            CA = pos[symbols.index('Cu')]
            for i, v in zip(donors, vecs):
                pos[i] = CA + 2.3 * v
            return pos
        return move
    res = optimize(X, to(berry(1)))
    assert res['shape_start']['shape'] == 'TBPY-5' and res['shape']['shape'] == 'SPY-5'
    assert res['shape_check'] == 'changed'
    info = json.loads(res['xyz'].splitlines()[1])['uma']
    assert info['shape_check'] == 'changed'
    assert list(info['shape_start'])[0] == 'TBPY-5' and list(info['shape'])[0] == 'SPY-5'
    assert optimize(X, lambda s, p, d: p)['shape_check'] == 'kept'


def test_lost_donor_leaves_a_smaller_polyhedron():
    X = mace.ComplexFromLigands(['[Cl-:1]'] * 6, '[Fe+3]', 'OH').GetStereomers('CA')[0]
    X.AddConformers(numConfs = 1)
    def move(symbols, pos, donors):
        CA = pos[symbols.index('Fe')]
        pos[donors[0]] += pos[donors[0]] - CA
        return pos
    res = optimize(X, move)
    assert len(res['lost_donors']) == 1 and res['shape_check'] == 'donor lost'
    assert res['shape_start']['shape'] == 'OC-6' and res['shape']['shape'] == 'vOC-5'


@pytest.mark.parametrize('ligand, n', [('[*:4]([CH2])[CH2]', 2), ('[*:4]([H])[H]', 2),
                                       ('[*:4]([CH2])([CH])[CH2]', 3)])
def test_lost_haptic_ligand(ligand, n):
    '''The centre of a haptic ligand without a ring follows its atoms'''
    X = mace.ComplexFromLigands(['[Cl-:1]', '[Cl-:2]', '[NH3:3]', ligand], '[Pt+2]', 'SP')
    X.AddConformers(numConfs = 1)
    assert optimize(X, lambda s, p, d: p)['shape_check'] == 'kept'
    (centre, atoms), = X._haptic_DAs.items()
    assert len(atoms) == n
    from mace import _uma
    idxs = _uma.ConformerToAtoms(X, 0)[1]
    ligand_atoms = list(atoms)
    ligand_atoms += [b.GetIdx() for a in atoms for b in X.mol3D.GetAtomWithIdx(a).GetNeighbors()
                     if b.GetIdx() != centre and b.GetAtomicNum() == 1 and b.GetIdx() not in atoms]
    def move(symbols, pos, donors):
        mine = [idxs.index(a) for a in ligand_atoms]
        v = np.mean([pos[idxs.index(a)] for a in atoms], axis = 0) - pos[symbols.index('Pt')]
        pos[mine] += 1.5 * v
        return pos
    res = optimize(X, move)
    assert len(res['lost_donors']) == 1 and res['shape_check'] == 'donor lost'
    assert res['shape']['shape'] == 'mvOC-3'
