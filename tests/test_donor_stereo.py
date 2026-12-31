"""Stereochemistry of donor atoms, i.e. of atoms bonded to the central atom.

Since RDKit 2022.03, a dative bond does not count as a neighbour in stereo
perception, so a donor atom whose fourth neighbour is the metal (for example,
the NH of a coordinated secondary amine) loses its chirality on SMILES
parsing and canonicalization. **epic-mace** must keep it, whatever the RDKit
version.

The reference stereomer counts were obtained with RDKit 2020.09.5, the last
version known to work correctly with **epic-mace** 0.6.
"""

import numpy as np
import pytest
from rdkit import Chem

import mace
from mace import ComplexFromLigands


CO = '[C-:1]#[O+]'


def _id(smiles):
    '''Stereo-aware identifier of a SMILES (via mace's own parser/writer)'''
    return mace.MolToSmiles(mace.MolFromSmiles(smiles))


# --- parsing and writing -------------------------------------------------

@pytest.mark.parametrize('smiles, same, inverted', [
    ('C[N@@H](CC)->[Pt]', 'CC[N@H](C)->[Pt]', 'CC[N@@H](C)->[Pt]'),
    ('[Pt]<-[N@@H](C)CC', 'C[N@@H](CC)->[Pt]', 'C[N@H](CC)->[Pt]'),
    ('C[N@@](CC)(O)->[Pt]', 'CC[N@](C)(O)->[Pt]', 'CC[N@@](C)(O)->[Pt]'),
    ('F[C@@](Cl)(Br)->[Pt]', 'Cl[C@](F)(Br)->[Pt]', 'Cl[C@@](F)(Br)->[Pt]'),
])
def test_donor_chirality_is_kept(smiles, same, inverted):
    assert '@' in _id(smiles)
    assert _id(smiles) == _id(same)
    assert _id(smiles) != _id(inverted)


def test_written_smiles_round_trip():
    smiles = 'C[N@@H](CC)->[Pt]'
    once = _id(smiles)
    assert _id(once) == once


def test_achiral_donor_gets_no_stereo_tag():
    assert '@' not in _id('C[N@@H](C)->[Pt]')


def test_dative_bond_is_kept():
    mol = mace.MolFromSmiles('C[N@@H](CC)->[Pt]')
    types = {str(b.GetBondType()) for b in mol.GetBonds()}
    assert 'DATIVE' in types


# --- stereomer search ----------------------------------------------------

# (name in performance/ligands/cleared_ligands/csd_ligands.csv, geometry,
#  ligand SMILES, reference number of stereomers for regime "all")
LIGANDS_ALL = [
    ('SP299', 'SP', 'C(C[NH:1]CC[NH:1]CC[NH2:1])[NH2:1]', 2),
    ('SP507', 'SP', 'c1ccc(C[N:1]2CCC[N:1](Cc3ccccc3)CC[NH:1]CCC[NH:1]CC2)cc1', 6),
    ('SP335', 'SP', 'CC1=[N:1]C(C)C[NH:1]C(C)(C)CC(C)=[N:1]C(C)C[NH:1]C(C)(C)C1', 6),
    ('OH236', 'OH', 'CC(C)(C)C(Nc1cccc(C[N:1](Cc2ccccc2)Cc2cccc[n:1]2)[n:1]1)=[O:1]', 3),
]


def _complex(geom, smiles):
    n = sum(1 for a in Chem.MolFromSmiles(smiles).GetAtoms() if a.GetAtomMapNum())
    total = 4 if geom == 'SP' else 6
    CA = '[Pd+2]' if geom == 'SP' else '[Ru+2]'
    return ComplexFromLigands([smiles] + [CO]*(total - n), CA, geom)


@pytest.mark.parametrize('name, geom, smiles, n_ref', LIGANDS_ALL,
                         ids = [_[0] for _ in LIGANDS_ALL])
def test_stereomers_with_donor_stereocentres(name, geom, smiles, n_ref):
    X = _complex(geom, smiles)
    Xs = X.GetStereomers(regime = 'all', minTransCycle = 12 if geom == 'SP' else None,
                         merRule = True)
    assert len(Xs) == n_ref
    # all stereomers are pairwise different
    for i in range(len(Xs)):
        for j in range(i + 1, len(Xs)):
            assert not Xs[i].IsEqual(Xs[j])


def _donor_tags_from_3D(X, confId):
    '''Chiral tags of donor N atoms: (from the molecular graph, from 3D)'''
    from mace._smiles_parsing import _SingleBondCopy
    mol = Chem.Mol(X.mol3D)
    mol.RemoveAllConformers()
    mol.AddConformer(Chem.Conformer(X.mol3D.GetConformer(confId)), assignId = True)
    graph = _SingleBondCopy(mol)
    Chem.AssignStereochemistry(graph, cleanIt = True, force = True)
    geom = _SingleBondCopy(mol)
    Chem.AssignStereochemistryFrom3D(geom, confId = 0)
    idxs = [a.GetIdx() for a in graph.GetAtoms()
            if a.GetSymbol() == 'N' and a.GetChiralTag() != Chem.ChiralType.CHI_UNSPECIFIED]
    cip_graph = {i: graph.GetAtomWithIdx(i).GetProp('_CIPCode') for i in idxs
                 if graph.GetAtomWithIdx(i).HasProp('_CIPCode')}
    cip_geom = {i: geom.GetAtomWithIdx(i).GetProp('_CIPCode') for i in idxs
                if geom.GetAtomWithIdx(i).HasProp('_CIPCode')}
    return idxs, cip_graph, cip_geom


def test_conformers_follow_donor_stereo():
    X = _complex('SP', LIGANDS_ALL[0][2])
    Xs = X.GetStereomers(regime = 'all', minTransCycle = 12, merRule = True)
    for k, Y in enumerate(Xs):
        confId = Y.AddConformer(randomSeed = 1000 + k)
        assert confId != -1
        idxs, cip_graph, cip_geom = _donor_tags_from_3D(Y, confId)
        assert idxs, 'the stereomer has no donor N stereocentres'
        assert cip_graph and cip_graph == cip_geom


# --- export and import ---------------------------------------------------

def test_xyz_round_trip_keeps_donor_stereo(tmp_path):
    X = _complex('SP', LIGANDS_ALL[0][2])
    Xs = X.GetStereomers(regime = 'all', minTransCycle = 12, merRule = True)
    path = str(tmp_path / 'complex.xyz')
    restored = []
    for k, Y in enumerate(Xs):
        assert Y.AddConformer(randomSeed = 2000 + k) != -1
        Y.ToXYZ(path)
        Z = mace.ComplexFromXYZFile(path)
        assert Y.IsEqual(Z)
        restored.append(Z)
    assert not restored[0].IsEqual(restored[1])


def test_complex_from_mol_keeps_donor_stereo():
    X = _complex('SP', LIGANDS_ALL[0][2])
    Xs = X.GetStereomers(regime = 'all', minTransCycle = 12, merRule = True)
    Ys = [mace.ComplexFromMol(Chem.Mol(Y.mol), 'SP') for Y in Xs]
    assert Xs[0].IsEqual(Ys[0]) and Xs[1].IsEqual(Ys[1])
    assert not Ys[0].IsEqual(Ys[1])


# --- thioethers and selenoethers -----------------------------------------

@pytest.mark.parametrize('smiles, same, inverted', [
    ('C[S@@](CC)->[Pt]', 'CC[S@](C)->[Pt]', 'CC[S@@](C)->[Pt]'),
    ('C[Se@@](CC)->[Pt]', 'CC[Se@](C)->[Pt]', 'CC[Se@@](C)->[Pt]'),
])
def test_chalcogen_ether_chirality_is_kept(smiles, same, inverted):
    assert '@' in _id(smiles)
    assert _id(smiles) == _id(same)
    assert _id(smiles) != _id(inverted)


@pytest.mark.parametrize('donor, n', [
    ('CC[S:1]C', 2), ('CC[Se:1]C', 2), ('CC[P:1](C)CCC', 2),
    ('C[S:1]C', 1), ('CC[S-:1]', 1), ('CC[O:1]C', 1), ('CC(N)=[S:1]', 1),
])
def test_which_donors_are_stereocentres(donor, n):
    X = ComplexFromLigands([donor] + ['[Cl-:1]']*3, '[Pt+2]', 'SP')
    assert len(X.GetStereomers('all', dropEnantiomers = False)) == n


def _count(ligands, dropEnantiomers):
    X = ComplexFromLigands(ligands, '[Ru+2]', 'OH')
    return len(X.GetStereomers('all', dropEnantiomers = dropEnantiomers))


def test_sns_pincer_stereomers():
    '''mer: 3 arrangements x 2 (N) x 4 (S, S) = 24; fac: 6 x 2 x 4 = 48.
    A mirror image is another stereomer, except for the 12 mer stereomers
    with both S substituents on one side: (72 + 12)/2 = 42'''
    SNS = 'CC[S:1]CC[NH:1]CC[S:1]CC'
    assert _count([SNS, CO, '[H-:1]', '[Cl-:1]'], False) == 72
    assert _count([SNS, CO, '[H-:1]', '[Cl-:1]'], True) == 42


def test_conformers_keep_the_configuration_of_sulfur():
    X = ComplexFromLigands(['CC[S:1]CC[NH:1]CC[S:1]CC', CO, '[H-:1]', '[Cl-:1]'], '[Ru+2]', 'OH')
    for Y in X.GetStereomers('all')[::7]:
        Y.AddConformers(numConfs = 3, rmsThresh = 0)
        assert Y.GetNumConformers()
        tags = [(a.GetIdx(), str(a.GetChiralTag())) for a in Y.mol3D.GetAtoms() if a.GetSymbol() == 'S']
        assert len(tags) == 2 and all('TETRAHEDRAL' in tag for _, tag in tags)
        for idx, tag in tags:
            atom, signs = Y.mol3D.GetAtomWithIdx(idx), set()
            nbrs = [b.GetOtherAtomIdx(idx) for b in atom.GetBonds()]
            for confId in range(Y.GetNumConformers()):
                pos = Y.mol3D.GetConformer(confId).GetPositions()
                a, b, c = [pos[i] - pos[idx] for i in nbrs]
                signs.add(bool(a.dot(np.cross(b, c)) > 0))
            assert len(signs) == 1
