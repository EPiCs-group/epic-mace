'''Tests of the methods of mace.Complex that work with conformers, extract
ligands, compare complexes and copy them.'''

import copy
import pickle

import numpy as np
import pytest
from rdkit import Chem

import mace
from mace import Complex, ComplexFromLigands, ComplexFromMol, ComplexFromXYZFile


CISPLATIN = '[NH3:1]->[Pt+2](<-[NH3:2])(<-[Cl-:3])<-[Cl-:4]'
CLATHROCHELATE = 'C[B-]12O[N:1]=C(Cl)C(Cl)=[N:1]O[B-](C)(O[N:1]=C(Cl)C(Cl)=[N:1]O1)O[N:1]=C(Cl)C(Cl)=[N:1]O2'


def en_complex():
    return ComplexFromLigands(['[NH2:1]CC[NH2:2]', '[Cl-:3]', '[Cl-:4]'], '[Pt+2]', 'SP')


def positions(mol, confId):
    return mol.GetConformer(confId).GetPositions()


# comparison

def test_complexes_of_different_geometries_are_not_equal():
    X, Y = Complex(CISPLATIN, 'SP'), Complex(CISPLATIN, 'TET')
    assert X.IsEqual(Complex(CISPLATIN, 'SP'))
    assert not X.IsEqual(Y) and not X.IsEnantiomer(Y)


# initialization from Mol

def test_complex_from_plain_mol(tmp_path):
    # map numbers only, without the isotopic labels of mace.MolFromSmiles
    mol = Chem.MolFromSmiles(CISPLATIN)
    X = ComplexFromMol(mol, 'SP')
    assert X.AddConformer(randomSeed = 1) == 0
    assert mol.GetNumConformers() == 0   # the molecule of the user is not changed
    assert Complex(X.smiles_init, 'SP').IsEqual(X)
    path = str(tmp_path / 'x.xyz')
    X.ToXYZ(path)
    assert ComplexFromXYZFile(path).IsEqual(X)


# rules of the stereomer search

def test_mer_rule_does_not_depend_on_atom_order():
    X = ComplexFromLigands([CLATHROCHELATE], '[Fe+2]', 'OH')
    Y = Complex(mace.MolToSmiles(X.mol), 'OH')
    assert X._FindMerOnly() == Y._FindMerOnly() == []


# conformers

def test_methods_without_conformers():
    X = Complex(CISPLATIN, 'SP')
    X.RemoveAllConformers()
    X.OrderConfsByEnergy()
    assert X.GetRepresentativeConfs() == []
    with pytest.raises(ValueError, match = 'no conformers'):
        X.GetOutputAtoms()


def test_energy_order_after_removal_of_a_conformer():
    X = en_complex()
    assert X.AddConformers(4, randomSeed = 1) == [0, 1, 2, 3]
    X.RemoveConformer(0)
    Es = sorted(X.GetConfEnergy(k) for k in (1, 2, 3))
    assert X.GetConfEnergy(X.GetMinEnergyConfId(0)) == Es[0]
    with pytest.raises(ValueError):
        X.GetMinEnergyConfId(3)
    X.OrderConfsByEnergy()
    assert [X.GetConfEnergy(k) for k in range(3)] == Es
    with pytest.raises(ValueError, match = 'Bad conformer ID'):
        X.RemoveConformer(3)


def test_selection_of_conformers_does_not_move_them():
    X = ComplexFromLigands(['CCCC[NH2:1]', '[Cl-:2]', '[Cl-:3]', '[NH3:4]'], '[Pt+2]', 'SP')
    X.AddConformers(6, rmsThresh = 0.1, randomSeed = 1)
    X.GetRepresentativeConfs(2, dropCloseEnergy = False)
    for confId in range(X.GetNumConformers()):
        ref = positions(X.mol3Dx, confId)
        for mol in (X.mol3D, X.mol):
            assert np.allclose(positions(mol, confId), ref[:mol.GetNumAtoms()])


def test_copy_and_pickle_keep_conformers():
    X = en_complex()
    X.AddConformers(2, randomSeed = 1)
    for Y in (copy.deepcopy(X), pickle.loads(pickle.dumps(X))):
        for confId in (0, 1):
            assert Y.GetConfEnergy(confId) == X.GetConfEnergy(confId)
            # RDKit pickles coordinates in single precision
            assert np.allclose(positions(Y.mol3Dx, confId), positions(X.mol3Dx, confId), atol = 1e-5)
        assert Y.AddConformer(randomSeed = 1) == 0
        assert X.GetNumConformers() == 2


def test_constrained_conformers_follow_the_chosen_conformer_of_the_core():
    core = ComplexFromLigands(['[1*][NH:1]CC[NH2:2]', '[Cl-:3]', '[Cl-:4]'], '[Pt+2]', 'SP')
    core.AddConformers(3, randomSeed = 1)
    mol = mace.AddSubsToMol(core.mol, {'R1': Chem.MolFromSmiles('[*]CC')})
    X = ComplexFromMol(mol, 'SP')
    match = X.mol.GetSubstructMatch(mace._complex_object._RemoveRs(core.mol))
    N = len(match)
    for confId in range(3):
        flags = X.AddConstrainedConformers(core, confId = confId, numConfs = 2)
        assert len(flags) == 2
        ref = positions(mace._complex_object._RemoveRs(core.mol), confId)
        for flag in flags:
            diff = positions(X.mol, flag)[list(match)] - ref
            rms = np.sqrt((diff**2).sum()/N)
            assert rms < 0.2
            assert X.mol3Dx.GetConformer(flag).GetDoubleProp('EmbedRMS') == pytest.approx(rms, abs = 1e-3)


def test_constrained_conformer_needs_a_stereomer():
    core = Complex(CISPLATIN, 'SP')
    core.AddConformer(randomSeed = 1)
    X = Complex(CISPLATIN.replace(':2]', ':1]'), 'SP')
    with pytest.raises(ValueError, match = 'not unique'):
        X.AddConstrainedConformer(core)


# substituents

def test_one_molecule_for_two_substituents():
    core = mace.MolFromSmiles('[Cl-:1]->[Pt+2](<-[Cl-:2])(<-[NH2:3][1*])<-[NH2:4][2*]')
    methyl = Chem.MolFromSmiles('[*]C')
    mol = mace.AddSubsToMol(core, {'R1': methyl, 'R2': methyl})
    assert mol.GetNumAtoms() == 7
    assert Chem.MolToSmiles(methyl) == '*C'   # the molecule of the user is not changed


# ligand of a complex

@pytest.mark.parametrize('ligand', [
    '[P@:1](C)(CC)c1ccccc1', '[P@@:1](C)(CC)c1ccccc1', 'C[P@:1](CC)c1ccccc1', 'CC[P@:1](C)c1ccccc1',
])
def test_bonded_ligand_keeps_the_configuration_of_the_donor(ligand):
    X = ComplexFromLigands([ligand, '[Cl-:2]', '[Cl-:3]', '[Br-:4]'], '[Pt+2]', 'SP')
    N = X.mol.GetNumAtoms()
    for shift in range(N):
        # the metal takes different places among the neighbours of P
        mol = Chem.RenumberAtoms(X.mol, [(i + shift) % N for i in range(N)])
        Y = ComplexFromMol(mol, 'SP')
        assert Y.AddConformer(randomSeed = 1) == 0
        smiles = Chem.MolToSmiles(Chem.RemoveHs(Y.GetBondedLigand(1)))
        Z = ComplexFromLigands([smiles, '[Cl-:2]', '[Cl-:3]', '[Br-:4]'], '[Pt+2]', 'SP')
        assert Z.IsEqual(X), smiles


# XYZ files

@pytest.mark.parametrize('ligands, CA, geom', [
    (['[*:1][C-]1C=CC=C1', '[*:1][C-]1C=CC=C1'], '[Fe+2]', 'SAN'),
    (['[*:1][C-]1C=CC=C1', '[C-:1]#[O+]', '[C-:1]#[O+]', '[C-:1]#[O+]'], '[Mn+]', 'TET'),
])
@pytest.mark.parametrize('numbering', ['template', 'legacy'])
def test_cp_complex_is_read_back_from_xyz(tmp_path, ligands, CA, geom, numbering):
    X = ComplexFromLigands(ligands, CA, geom)
    X.numbering = numbering
    X = X.GetStereomers('CA')[0]
    X.AddConformers(2, randomSeed = 1)
    path = str(tmp_path / 'x.xyz')
    X.ToMultipleXYZ(path)
    Y = ComplexFromXYZFile(path)
    Y.numbering = numbering
    assert Y.IsEqual(X) and Y.GetNumConformers() == 2
    for confId in range(2):
        symbols, coords = X.GetOutputAtoms(confId)
        symbols2, coords2 = Y.GetOutputAtoms(confId)
        assert symbols == symbols2
        assert np.allclose(coords, coords2, atol = 5e-4)


def test_empty_xyz_file(tmp_path):
    path = tmp_path / 'x.xyz'
    path.write_text('')
    with pytest.raises(ValueError, match = 'Bad XYZ file'):
        ComplexFromXYZFile(str(path))
