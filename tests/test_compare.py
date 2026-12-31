'''Tests of the superposition of structures (mace/_compare.py) and of the
schematic drawings (mace/_schematic.py)'''

from xml.dom import minidom

import numpy as np
import pytest
from rdkit import Chem

import mace
from mace import _compare, _schematic
from mace._compare import Structure, Superpose


SYSTEMS = {
    'en2': (['[NH2:1]CC[NH2:1]']*2 + ['[Cl-:1]']*2, '[Co+3]', 'OH'),
    # turned phenyl rings, methyl groups and fluorine atoms
    'dppe': (['c1ccccc1[P:1](c1ccccc1)CC[PH2:1]', '[Cl-:1]', '[Cl-:1]'], '[Pd+2]', 'SP'),
    'tBu': (['CC(C)(C)[PH2:1]', 'FC(F)(F)[PH2:1]', '[Cl-:1]', '[Cl-:1]'], '[Pt+2]', 'SP'),
    'ferrocene': (['[*:1][C-]1C=CC=C1']*2, '[Fe+2]', 'SAN'),
}


def structures(name, num_confs = 2):
    ligands, metal, geom = SYSTEMS[name]
    out = []
    for X in mace.ComplexFromLigands(ligands, metal, geom).GetStereomers('CA'):
        X.AddConformers(numConfs = num_confs, randomSeed = 7)
        out += [Structure(X, k) for k in range(X.GetNumConformers())]
    return out


def lowest_rmsd(A, B):
    '''Over all symmetries of the whole molecule'''
    a, b = _compare._Graph(A, A.nodes, {}), _compare._Graph(B, B.nodes, {})
    real = [k for k, i in enumerate(A.nodes) if A.symbols[i] != 'X']
    Q = A.coords[[A.nodes[k] for k in real]]
    best = np.inf
    for match in b.GetSubstructMatches(a, uniquify = False, maxMatches = 100000):
        if any((i == A.metal) != (B.nodes[j] == B.metal) for i, j in zip(A.nodes, match)):
            continue
        P = B.coords[[B.nodes[match[k]] for k in real]]
        R, t = _compare._Fit(P, Q)
        best = min(best, _compare._RMS(P @ R.T + t, Q))
    return best


@pytest.mark.parametrize('name', sorted(SYSTEMS))
def test_lowest_rmsd(name):
    '''The search over donors and branches finds the same as a brute force
    search over all symmetries'''
    items = structures(name)
    assert len(items) > 1
    for A in items:
        for B in items:
            res = Superpose(A, B)
            assert res.what == 'molecule'
            assert res.rmsd == pytest.approx(lowest_rmsd(A, B), abs = 1e-3)
            assert set(res.pairs) == set(A.nodes) and set(res.pairs.values()) == set(B.nodes)


def moved(S, matrix):
    '''The same structure in another place'''
    other = object.__new__(Structure)
    other.__dict__.update(S.__dict__)
    other.coords = S.coords @ matrix.T + [1.0, -2.0, 3.0]
    return other


def rotation():
    q, r = np.linalg.qr(np.random.default_rng(3).normal(size = (3, 3)))
    return q*np.sign(np.linalg.det(q))


@pytest.mark.parametrize('fit', ['molecule', 'sphere', 'part'])
def test_same_structure(fit):
    A = structures('dppe')[0]
    B = moved(A, rotation())
    res = Superpose(A, B, fit)
    assert res.rmsd < 1e-4 and res.rmsd_sphere < 1e-4 and not res.mirrored
    assert np.allclose(B.coords @ res.R.T + res.t, A.coords, atol = 1e-4)
    assert len(res.matched) == len(A.nodes)


def test_mirror_image():
    A = structures('en2')[0]
    B = moved(A, -rotation())
    assert Superpose(A, B).rmsd > 0.3
    res = Superpose(A, B, mirror = True)
    assert res.mirrored and res.rmsd < 1e-4 and np.linalg.det(res.R) == pytest.approx(-1)
    # not used without need
    assert not Superpose(A, A, mirror = True).mirrored


def test_matching_part():
    '''Stereomers that differ in the ligands next to a pincer are placed on
    the pincer, and the RMSD fit is still the lowest'''
    X = mace.ComplexFromLigands(['C[P:1](C)CC[NH:1]CC[P:1](C)C', '[H-:1]', '[Cl-:1]', '[C-:1]#[O+]'],
                                '[Ru+2]', 'OH')
    items = {}
    for Y in X.GetStereomers('CA'):
        if Y.AddConformer(randomSeed = 1) == 0:
            items.setdefault(Y.GetIUPACDescriptor()['text'], Structure(Y))
    A, B = items['OC-6-52'], items['OC-6-32']
    whole, part = Superpose(A, B), Superpose(A, B, 'part')
    assert whole.rmsd < part.rmsd
    assert len(part.matched) >= 12 and len(part.matched) > len(whole.matched)


def test_family():
    '''Members of a family are compared by their common core'''
    items = []
    for smiles in ('[*]C', '[*]C(C)C'):
        core = mace.ComplexFromLigands(['[1*][P:1]([1*])CC[NH2:1]', '[Cl-:1]', '[Cl-:1]'], '[Pt+2]', 'SP')
        mol, template = mace.Template.FromCore(core.mol, {'R1': Chem.MolFromSmiles(smiles)})
        X = mace.ComplexFromMol(mol, 'SP')
        X.SetTemplate(template)
        X = X.GetStereomers('CA')[0]
        X.AddConformer(randomSeed = 1)
        items.append(Structure(X))
    res = Superpose(*items)
    # Pt, P, N, 2 Cl and 2 C of the backbone
    assert res.what == 'core' and len(res.pairs) == 7
    assert res.rmsd < 0.6


def test_different_donors():
    A, B = structures('en2', 1)[0], structures('tBu', 1)[0]
    with pytest.raises(ValueError, match = 'donor'):
        Superpose(A, B)


def test_spheres():
    A, B = structures('en2', 1)
    distances, angles = _compare.CompareSpheres(A, [(B, Superpose(A, B)), (B, None)])
    assert len(distances) == 6 and len(angles) == 15
    assert all(1.8 < val < 2.6 for item in distances for val in item['values'][:2])
    assert all(item['values'][2] is None for item in distances + angles)
    # cis-dichloride against trans-dichloride
    cl = next(item for item in angles if item['atoms'].count('Cl') == 2)
    assert sorted(round(val/90) for val in cl['values'][:2]) == [1, 2]


@pytest.mark.parametrize('name', sorted(SYSTEMS))
def test_schematic(name):
    ligands, metal, geom = SYSTEMS[name]
    X = mace.ComplexFromLigands(ligands, metal, geom).GetStereomers('CA')[0]
    svg = minidom.parseString(_schematic.Schematic(X))
    assert len(svg.getElementsByTagName('text')) == len(X._DAs)
    assert len(svg.getElementsByTagName('circle')) == len(X._DAs) + 1
    assert len(svg.getElementsByTagName('path')) == len(X._DAs) + len(_schematic.ChelatePairs(X))
    assert len(_schematic.ChelatePairs(X)) == {'en2': 2, 'dppe': 1}.get(name, 0)


#%% Superposition on three atoms

def turned(S):
    '''Copy of a structure, turned and moved'''
    return moved(S, rotation())


def test_three_atoms_of_the_same_structure():
    A = structures('dppe')[0]
    B = turned(A)
    # the metal, a phosphorus atom and an atom of a phenyl ring
    P = next(d for d in A.donors if A.symbols[d] == 'P')
    ring = next(i for i in A.nodes if A.symbols[i] == 'C' and
                sum(i in bond for bond in A.edges) == 2)
    atoms = [A.metal, P, ring]
    found = _compare.FindAtoms(A, B, atoms)
    R, t, rmsd, res = _compare.SuperposeAtoms(A, B, atoms, found)
    assert rmsd < 1e-3 and res.rmsd < 1e-3
    assert np.abs(B.coords @ R.T + t - A.coords).max() < 1e-3


def test_three_atoms_are_superimposed_not_the_rest():
    A, B = [S for S in structures('en2', 1)][:2]
    N1, N2 = next((i, j) for i in A.donors for j in A.donors if i < j and A.symbols[i] == A.symbols[j] == 'N' and
                  any({i, c} in map(set, A.edges) and {c, d} in map(set, A.edges) and {d, j} in map(set, A.edges)
                      for c in A.nodes for d in A.nodes if A.symbols[c] == A.symbols[d] == 'C'))
    atoms = [A.metal, N1, N2]
    found = _compare.FindAtoms(A, B, atoms)
    assert found[0] == B.metal and {B.symbols[i] for i in found[1:]} == {'N'}
    R, t, rmsd, res = _compare.SuperposeAtoms(A, B, atoms, found)
    assert rmsd == pytest.approx(_compare._RMS(A.coords[atoms], (B.coords @ R.T + t)[found]))
    # the chelate ring fits, the cis and the trans isomer do not
    assert rmsd < 0.15 and res.rmsd >= Superpose(A, B).rmsd - 1e-3 > 0.3


def test_three_atoms_of_different_complexes():
    A, B = structures('dppe', 1)[0], structures('en2', 1)[0]
    with pytest.raises(ValueError, match = 'different donor atoms'):
        _compare.FindAtoms(A, B, [A.metal] + A.donors[:2])

    def cis(S, symbol):
        '''The metal, a chlorine atom and a donor atom next to it'''
        Cl = next(d for d in S.donors if S.symbols[d] == 'Cl')
        vec = S.coords - S.coords[S.metal]
        return [S.metal, Cl, next(d for d in S.donors if S.symbols[d] == symbol and abs(vec[d] @ vec[Cl]) < 2)]

    atoms_A, atoms_B = cis(A, 'P'), cis(B, 'N')
    R, t, rmsd, res = _compare.SuperposeAtoms(A, B, atoms_A, atoms_B)
    assert res is None and rmsd < 1.0 and np.linalg.det(R) == pytest.approx(1)


def test_bad_atoms():
    A = next(S for S in structures('en2', 1) if S.symbols.count('Cl') == 2)
    B = next(S for S in structures('en2', 1)
             if np.dot(*[S.coords[d] - S.coords[S.metal] for d in S.donors if S.symbols[d] == 'Cl']) < -4)
    line = [B.metal] + [d for d in B.donors if B.symbols[d] == 'Cl']
    with pytest.raises(ValueError, match = 'one line'):
        _compare.CheckAtoms(B, line)
    for atoms in ([0, 1], [0, 1, 1], [0, 1, 1000], [0, 1, -1]):
        with pytest.raises(ValueError, match = 'three different atoms'):
            _compare.CheckAtoms(A, atoms)
    # hydrogens on carbon are not compared, so they have no partners
    hydrogen = next(i for i, symbol in enumerate(A.symbols) if symbol == 'H' and i not in A.nodes)
    with pytest.raises(ValueError, match = 'partners'):
        _compare.FindAtoms(A, B, [A.metal, A.donors[0], hydrogen])
