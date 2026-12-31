'''Contains functions for initializing the Complex object from MACE-generated
XYZ-files
'''

#%% Imports

import json, os

from rdkit import Chem
from rdkit.Chem import AllChem
from rdkit.Geometry.rdGeometry import Point3D

from ._complex_init_mols import ComplexFromMol
from ._smiles_parsing import _ParseSmiles, _LabelBase


#%% Functions

def _RestoreMol(mol, symbols, name):
    '''Renumbers atoms by their map numbers and restores the labels of donor
    atoms
    
    Arguments:
        mol (Type[Chem.Mol]): molecule in which the map number of an atom is
            its index in the original molecule
        symbols (List[str]): expected symbols of atoms; the molecule can have
            fewer atoms (no hydrogens)
        name (str): name of the SMILES for the error message
    
    Returns:
        Type[Chem.Mol]: restored molecule
    '''
    maps = [atom.GetAtomMapNum() for atom in mol.GetAtoms()]
    for atom in mol.GetAtoms():
        atom.SetAtomMapNum(0)
    mol = Chem.RenumberAtoms(mol, sorted(range(len(maps)), key = lambda i: maps[i]))
    if any(atom.GetSymbol() != symbol for atom, symbol in zip(mol.GetAtoms(), symbols)):
        raise ValueError(f'Bad XYZ file: atom numbering in {name} and coordinates block do not match')
    for atom in mol.GetAtoms():
        if atom.GetIsotope() and 'DATIVE' in [str(b.GetBondType()) for b in atom.GetBonds()]:
            atom.SetAtomMapNum(atom.GetIsotope() % _LabelBase)
    
    return mol


def _DropAddedHydrogens(mol, mol3D, n_added):
    '''Removes the last n_added atoms, the hydrogens added to Cp and arene
    rings on export, and restores the charges and bonds of the rings'''
    N = mol3D.GetNumAtoms()
    ed = Chem.EditableMol(mol3D)
    for idx in range(N - 1, N - n_added - 1, -1):
        ed.RemoveAtom(idx)
    mol3D = ed.GetMol()
    for atom in mol.GetAtoms():
        atom3D = mol3D.GetAtomWithIdx(atom.GetIdx())
        atom3D.SetFormalCharge(atom.GetFormalCharge())
        atom3D.SetNumRadicalElectrons(atom.GetNumRadicalElectrons())
        atom3D.SetIsAromatic(atom.GetIsAromatic())
    for bond in mol.GetBonds():
        bond3D = mol3D.GetBondBetweenAtoms(bond.GetBeginAtomIdx(), bond.GetEndAtomIdx())
        bond3D.SetBondType(bond.GetBondType())
        bond3D.SetIsAromatic(bond.GetIsAromatic())
    Chem.SanitizeMol(mol3D)
    
    return mol3D


def _ReadXYZ(path):
    '''Text of a MACE-generated XYZ-file'''
    if not os.path.isfile(path):
        raise ValueError('Bad XYZ path: file does not exist')
    with open(path, 'r', encoding = 'utf-8') as inpf:
        return inpf.read()


def _ParseXYZ(text):
    '''Parses the text of a MACE-generated XYZ-file and prepares data for
    Complex initialization
    
    Arguments:
        text (str): text of MACE-generated XYZ file
    
    Returns:
        tuple containing molecules for mol, mol3D, and mol3Dx attributes,
            and dictionary containing other parameters
    '''
    text = [_.strip() for _ in text.splitlines()]
    # first check and split to blocks
    if not text or not text[0].isdigit():
        raise ValueError('Bad XYZ file: the first line must contain the number of atoms')
    N = int(text[0])
    if len(text) < N + 2:
        raise ValueError('Bad XYZ file: number of atoms in the coordinates block is less than specified in the first line')
    chunks = [text[i-N-1:i+1] for i in range(N + 1, len(text), N + 2)]
    # check format
    infos = []
    for i, chunk in enumerate(chunks):
        # first line format
        if not chunk[0].isdigit():
            raise ValueError('Bad XYZ file: the first line of a text chunk must contain the number of atoms')
        # second line format
        try:
            info = json.loads(chunk[1])
        except Exception as e:
            raise ValueError('Bad XYZ file: second line must be a JSON') from e
        if 'geom' not in info:
            raise ValueError('Bad XYZ file: second line must contain geometry of the central atom')
        if 'smiles' not in info or 'smiles3D' not in info or 'smiles3Dx' not in info:
            raise ValueError('Bad XYZ file: second line must contain SMILES strings of the complex')
        if 'dummies' not in info:
            raise ValueError('Bad XYZ file: second line must contain coordinates of dummies-helpers')
        if len(info['dummies']) % 3:
            raise ValueError('Bad XYZ file: bad number of dummies-helpers\' coordinates')
        if 'E' not in info:
            raise ValueError('Bad XYZ file: second line must contain MM energy of the complex')
        else:
            try:
                float(info['E'])
            except Exception as e:
                raise ValueError('Bad XYZ file: MM energy must be float') from e
        info['conf'] = i
        if 'rms' not in info:
            info['rms'] = -1.0
        # parse coordinates
        try:
            atoms = [_.split()[0] for _ in chunk[2:2+N]]
            coords = [Point3D(*[float(_) for _ in line.split()[1:4]]) for line in chunk[2:2+N]]
        except Exception as e:
            raise ValueError('Bad XYZ file: cannot read coordinates block') from e
        # atoms of the block are in the output order: restore the internal one
        info['order'] = None
        if isinstance(info.get('numbering'), dict) and 'order' in info['numbering']:
            order = info['numbering']['order']
            if not isinstance(order, list) or sorted(order) != list(range(N)):
                raise ValueError('Bad XYZ file: the order of atoms in the second line must be a permutation of atoms')
            info['order'] = order
            inverse = sorted(range(N), key = lambda k: order[k])
            atoms = [atoms[k] for k in inverse]
            coords = [coords[k] for k in inverse]
        info['atoms'] = atoms
        info['coords'] = coords
        infos.append(info)
    # check that smiles and atoms is equal everythere
    info0 = infos[0]
    for info1 in infos[1:]:
        if info0['geom'] != info1['geom']:
            raise ValueError('Bad XYZ file: geometry must be the same for all structures')
        if info0['smiles'] != info1['smiles'] or info0['smiles3D'] != info1['smiles3D'] or info0['smiles3Dx'] != info1['smiles3Dx']:
            raise ValueError('Bad XYZ file: SMILES must be the same for all structures')
        if info0['atoms'] != info1['atoms']:
            raise ValueError('Bad XYZ file: atoms in coordinates block must be the same for all structures')
        if len(info0['dummies']) != len(info1['dummies']):
            raise ValueError('Bad XYZ file: number of dummies must be equivalent for all structures')
        if info0['order'] != info1['order']:
            raise ValueError('Bad XYZ file: the order of atoms must be the same for all structures')
    # check molecules
    mol = _ParseSmiles(info0['smiles'], removeHs = False)
    mol3D = _ParseSmiles(info0['smiles3D'], removeHs = False)
    mol3Dx = _ParseSmiles(info0['smiles3Dx'], removeHs = False)
    if not mol or not mol3D or not mol3Dx:
        raise ValueError('Bad XYZ file: not readable SMILES')
    if mol3D.GetNumAtoms() != N:
        raise ValueError('Bad XYZ file: number of atoms in molecule and coordinates block do not match')
    if mol3Dx.GetNumAtoms() - mol3D.GetNumAtoms() != int(len(info0['dummies'])/3):
        raise ValueError('Bad XYZ file: bad number of atoms in mol3Dx')
    # restore the internal order of atoms and the labels of donor atoms
    symbols = ['*' if symbol == 'X' else symbol for symbol in atoms]
    n_dummies = len(info0['dummies'])//3
    mol = _RestoreMol(mol, symbols, 'SMILES')
    mol3D = _RestoreMol(mol3D, symbols, 'SMILES3D')
    # hydrogens of Cp and arene rings added on export are the last atoms of
    # both molecules; they are not a part of the complex (files of earlier
    # versions have none for arenes)
    n_added = mol3D.GetNumAtoms() - Chem.AddHs(mol).GetNumAtoms()
    if n_added < 0:
        raise ValueError('Bad XYZ file: SMILES and SMILES3D do not match')
    N -= n_added
    mol3Dx = _RestoreMol(mol3Dx, symbols[:N] + ['*']*n_dummies + symbols[N:], 'SMILES3Dx')
    if n_added:
        mol3D = _DropAddedHydrogens(mol, mol3D, n_added)
        mol3Dx = _DropAddedHydrogens(mol, mol3Dx, n_added)
        for info in infos:
            info['atoms'] = info['atoms'][:N]
            info['coords'] = info['coords'][:N]
    # final checks
    if Chem.MolToSmiles(mol, canonical = False) != Chem.MolToSmiles(Chem.RemoveHs(mol3D), canonical = False):
        raise ValueError('Bad XYZ file: SMILES and SMILES3D do not match')
    
    return mol, mol3D, mol3Dx, infos


def ComplexFromXYZFile(path):
    '''Reads MACE-generated XYZ-file and initializes the corresponding Complex object
    
    Arguments:
        path (str): path to MACE-generated XYZ file
    
    Returns:
        Type[Complex]: complex object
    '''
    return _ComplexFromXYZText(_ReadXYZ(path))


def _ComplexFromXYZText(text):
    '''The same as :func:`ComplexFromXYZFile` for the text of the file'''
    mol, mol3D, mol3Dx, infos = _ParseXYZ(text)
    # make Complex
    try:
        X = ComplexFromMol(mol, infos[0]['geom'])
    except ValueError as e:
        raise ValueError('Bad XYZ file: unsuccessful SMILES to Complex conversion: ' + e.args[0])
    except Exception as e:
        raise ValueError('Bad XYZ file: unknown error during SMILES to Complex conversion') from e
    # check stereo info
    if X.err_init:
        raise ValueError('Bad XYZ file: SMILES does not contain enough stereo information')
    # the complex keeps the order of atoms and the description of the file
    if infos[0]['order'] is not None:
        meta = {key: infos[0][key] for key in ('numbering', 'stereo', 'iupac', 'trex') if key in infos[0]}
        X._imported_meta = {'order': infos[0]['order'], 'meta': meta}
    # preset embedding
    X.mol3D = mol3D
    X.mol3Dx = mol3Dx
    X._SetEmbedding()
    # add conformers
    for info in infos:
        # add coords to mol
        conf = AllChem.Conformer()
        for atom in X.mol.GetAtoms():
            conf.SetAtomPosition(atom.GetIdx(), info['coords'][atom.GetIdx()])
        conf.SetDoubleProp('E', info['E'])
        conf.SetDoubleProp('EmbedRMS', info['rms'])
        X.mol.AddConformer(conf, assignId = True)
        # add mol3D and its coords
        conf3D = AllChem.Conformer()
        for atom in X.mol3D.GetAtoms():
            conf3D.SetAtomPosition(atom.GetIdx(), info['coords'][atom.GetIdx()])
        conf3D.SetDoubleProp('E', info['E'])
        conf3D.SetDoubleProp('EmbedRMS', info['rms'])
        X.mol3D.AddConformer(conf3D, assignId = True)
        # add mol3Dx
        conf3Dx = AllChem.Conformer()
        for atom in X.mol3Dx.GetAtoms():
            if atom.GetIdx() < X.mol3D.GetNumAtoms():
                conf3Dx.SetAtomPosition(atom.GetIdx(), info['coords'][atom.GetIdx()])
            else:
                i = atom.GetIdx() - X.mol3D.GetNumAtoms()
                p = Point3D(*info['dummies'][3*i:3*(i+1)])
                conf3Dx.SetAtomPosition(atom.GetIdx(), p)
        conf3Dx.SetDoubleProp('E', info['E'])
        conf3Dx.SetDoubleProp('EmbedRMS', info['rms'])
        X.mol3Dx.AddConformer(conf3Dx, assignId = True)
    
    return X


