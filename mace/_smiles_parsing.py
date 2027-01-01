'''Functions for parsing of ChemAxon SMILES

The ChemAxon parser avoids a bug of Chem.MolFromSmiles in RDKit 2020.09.1
(https://github.com/rdkit/rdkit/issues/3320, fixed from 2020.09.5).

They also keep the stereochemistry of donor atoms. Since RDKit 2022.03 a
dative bond does not count as a neighbour in stereo perception, so a donor
whose fourth neighbour is the central atom loses its chiral tag on parsing,
and the canonical SMILES writer gives such a tag the wrong parity. Here,
stereo perception and canonical ranking are done on a copy of the molecule
in which dative bonds are single bonds, and SMILES are written in that
canonical order by the non-canonical writer, which keeps the parity.
'''

#%% Imports

import re

from rdkit import Chem

from ._sandwich import _NormaliseSandwiches, _NormaliseFaces



#%% Stereochemistry of donor atoms

def _SanitizeFlags():
    '''Sanitization flags: all, except the conversion of metal-ligand
    single bonds to dative bonds (RDKit 2024.03 and later)'''
    flags = Chem.SanitizeFlags.SANITIZE_ALL
    if hasattr(Chem.SanitizeFlags, 'SANITIZE_CLEANUP_ORGANOMETALLICS'):
        flags ^= Chem.SanitizeFlags.SANITIZE_CLEANUP_ORGANOMETALLICS
    return flags


# A donor atom keeps its position in the isotope field (RDKit perceives
# stereochemistry from isotopes, not from atom map numbers). A genuine isotope
# of a donor atom shares the field: isotope = position + _LabelBase * mass number
_LabelBase = 100


def _GenuineIsotope(atom):
    '''Mass number of the isotope given by the user (0 if not given)'''
    if atom.GetAtomMapNum():
        return atom.GetIsotope() // _LabelBase
    
    return atom.GetIsotope()


def _SetLabel(atom, num):
    '''Sets the position of a donor atom: the atom map number and the
    isotope field, in which the genuine isotope is kept'''
    mass = _GenuineIsotope(atom)
    atom.SetAtomMapNum(num)
    atom.SetIsotope(num + _LabelBase*mass)


# S and Se: their ethers are stereocentres when coordinated (RDKit has no
# such stereocentres for Te; O inverts too easily)
_Chalcogens = (16, 34)


def _SingleBondCopy(mol):
    '''Returns a copy of the molecule in which dative bonds are single
    bonds; numbers of hydrogens are frozen, valences are not checked.
    
    A coordinated thio- or selenoether (two substituents, the
    central atom and a lone pair) is a stereocentre: it is pyramidal and does
    not invert freely. RDKit recognizes a three-coordinate chalcogen only as
    an onium cation, so such donors get the charge +1 in the copy
    
    Arguments:
        mol (Type[Chem.Mol]): RDKit molecule
    
    Returns:
        Type[Chem.RWMol]: modified copy, atom indexes are the same
    '''
    copy = Chem.RWMol(mol)
    for atom in copy.GetAtoms():
        atom.SetNumExplicitHs(atom.GetTotalNumHs())
        atom.SetNoImplicit(True)
    for bond in copy.GetBonds():
        if bond.GetBondType() == Chem.BondType.DATIVE:
            bond.SetBondType(Chem.BondType.SINGLE)
            donor = bond.GetBeginAtom()
            if donor.GetAtomicNum() in _Chalcogens and donor.GetDegree() == 3 and \
               not donor.GetFormalCharge() and not donor.GetIsAromatic():
                donor.SetFormalCharge(1)
    copy.UpdatePropertyCache(strict = False)
    Chem.FastFindRings(copy)
    
    return copy


def _AssignStereo(mol):
    '''Assigns stereochemistry (in place) so that chiral tags of donor
    atoms are kept: a tag stays if it is legitimate with dative bonds
    counted as ordinary bonds (as in RDKit 2020.09)
    
    Arguments:
        mol (Type[Chem.Mol]): RDKit molecule
    '''
    copy = _SingleBondCopy(mol)
    Chem.AssignStereochemistry(copy, cleanIt = True, force = True)
    Chem.AssignStereochemistry(mol, cleanIt = True, force = True)
    for atom in mol.GetAtoms():
        atom.SetChiralTag(copy.GetAtomWithIdx(atom.GetIdx()).GetChiralTag())
    
    return None


def _FindChiralCenters(mol, includeUnassigned = True):
    '''Chem.FindMolChiralCenters counting dative bonds as ordinary bonds'''
    copy = _SingleBondCopy(mol)
    Chem.AssignStereochemistry(copy, cleanIt = True, force = True)
    
    return Chem.FindMolChiralCenters(copy, includeUnassigned = includeUnassigned)


def _ParseSmiles(smiles, removeHs = True):
    '''Chem.MolFromSmiles keeping dative bonds and donor stereochemistry
    
    Arguments:
        smiles (str): SMILES
        removeHs (bool): remove explicit hydrogens
    
    Returns:
        Type[Chem.Mol]: RDKit molecule, or None if the SMILES is unreadable
    '''
    ps = Chem.SmilesParserParams()
    ps.removeHs = False
    ps.sanitize = False
    mol = Chem.MolFromSmiles(smiles, params = ps)
    if mol is None:
        return None
    mol = _NormaliseSandwiches(mol)
    try:
        Chem.SanitizeMol(mol, _SanitizeFlags())
        if removeHs:
            mol = Chem.RemoveHs(mol, sanitize = False)
            Chem.SanitizeMol(mol, _SanitizeFlags())
    except (ValueError, RuntimeError):
        return None
    _NormaliseFaces(mol)
    _AssignStereo(mol)
    
    return mol


def _WriteSmiles(mol):
    '''Canonical SMILES keeping donor stereochemistry
    
    Arguments:
        mol (Type[Chem.Mol]): RDKit molecule
    
    Returns:
        str: SMILES
    '''
    copy = _SingleBondCopy(mol)
    Chem.AssignStereochemistry(copy, cleanIt = True, force = True)
    ranks = list(Chem.CanonicalRankAtoms(copy, breakTies = True))
    order = sorted(range(len(ranks)), key = lambda i: ranks[i])
    mol = Chem.RenumberAtoms(mol, order)
    
    return _WriteSmilesInOrder(mol)


def _WriteSmilesInOrder(mol):
    '''Non-canonical SMILES (atoms in the order of their indexes) keeping
    donor stereochemistry
    
    Arguments:
        mol (Type[Chem.Mol]): RDKit molecule
    
    Returns:
        str: SMILES
    '''
    mol = Chem.Mol(mol)
    # without the flag that stereo was assigned (RenumberAtoms and other
    # editing drop it) the writer re-perceives stereo and removes the tags
    # of donor atoms
    mol.SetIntProp('_StereochemDone', 1)
    # atoms marked as centres of ring stereochemistry (e.g. the two S atoms
    # of a pincer ligand) are written by RDKit 2020.09 relative to each other,
    # and not with their own tags
    for atom in mol.GetAtoms():
        atom.ClearProp('_ringStereoAtoms')
    smiles = Chem.MolToSmiles(mol, canonical = False)
    # the writer of recent RDKit versions can give a donor atom the wrong
    # parity when it reorders its neighbours: check by reading the SMILES
    # back, invert the wrong tags, and write again
    wrong = _WrongParities(mol, smiles)
    if wrong:
        for idx in wrong:
            atom = mol.GetAtomWithIdx(idx)
            atom.SetChiralTag(_CHIs[not _CHIs.index(atom.GetChiralTag())])
        smiles = Chem.MolToSmiles(mol, canonical = False)
        for idx in wrong:
            atom = mol.GetAtomWithIdx(idx)
            atom.SetChiralTag(_CHIs[not _CHIs.index(atom.GetChiralTag())])
        if _WrongParities(mol, smiles):
            raise RuntimeError(f'Stereochemistry is not kept in SMILES: {smiles}')
    
    return smiles


_CHIs = [Chem.ChiralType.CHI_TETRAHEDRAL_CCW, Chem.ChiralType.CHI_TETRAHEDRAL_CW]


def _PermutationParity(seq, ref):
    '''Parity (0 even, 1 odd) of the permutation turning ref into seq'''
    seq = [ref.index(_) for _ in seq]
    parity = 0
    for i in range(len(seq)):
        while seq[i] != i:
            j = seq[i]
            seq[i], seq[j] = seq[j], seq[i]
            parity ^= 1
    
    return parity


def _WrongParities(mol, smiles):
    '''Indexes of atoms of mol whose tetrahedral chirality is not the same in
    the SMILES written from mol (the writer must have just been called on mol)
    '''
    order = list(mol.GetPropsAsDict(True, True)['_smilesAtomOutputOrder'])
    ps = Chem.SmilesParserParams()
    ps.removeHs = False
    ps.sanitize = False
    check = Chem.MolFromSmiles(smiles, params = ps)
    new_idx = {old: new for new, old in enumerate(order)}
    wrong = []
    for atom in mol.GetAtoms():
        tag = atom.GetChiralTag()
        if tag not in _CHIs:
            continue
        idx = atom.GetIdx()
        atom_check = check.GetAtomWithIdx(new_idx[idx])
        tag_check = atom_check.GetChiralTag()
        if tag_check not in _CHIs:
            wrong.append(idx)
            continue
        nbrs = [new_idx[b.GetOtherAtomIdx(idx)] for b in atom.GetBonds()]
        nbrs_check = [b.GetOtherAtomIdx(atom_check.GetIdx()) for b in atom_check.GetBonds()]
        same = (tag == tag_check) != bool(_PermutationParity(nbrs, nbrs_check))
        if not same:
            wrong.append(idx)
    
    return wrong


def _CanonSmiles(smiles):
    '''Chem.CanonSmiles keeping donor stereochemistry'''
    mol = _ParseSmiles(smiles)
    if mol is None:
        raise ValueError(f'Bad SMILES: {smiles}')
    
    return _WriteSmiles(mol)


#%% Functions

def _ParseBond(text):
    '''Parses bond
    
    Arguments:
        text (str): text of bond in the ChemAxon SMILES format
    
    Returns:
        dict: bond info
    '''
    info = {'closures': [],
            'branch_open': 0,
            'branch_close': 0,
            'usual_bond': True}
    # usual bond
    if text and text[-1] == '.':
        info['usual_bond'] = False
        text = text[:-1]
    # closures and branches
    while text:
        # closures
        flag = False
        for regex in [r'[-/\\~:=#$]*(\d)', r'[-/\\~:=#$]*\%(\d\d)']:
            m = re.match(regex, text)
            if m:
                info['closures'].append(int(m.group(1)))
                text = text[m.span()[1]:]
                flag = True
                break
        if flag:
            continue
        # branch closing
        m = re.match(r'\)+', text)
        if m:
            info['branch_close'] = m.span()[1]
            text = text[m.span()[1]:]
            continue
        # branch opening
        m = re.match(r'\([-/\\~:=#$]*', text)
        if m:
            info['branch_open'] += 1
            text = text[m.span()[1]:]
            continue
        # last bond
        if re.fullmatch(r'[-/\\~:=#$]', text):
            text = ''
            continue
        raise ValueError('Bad bond string')
    
    if info['branch_open'] > 1:
        raise ValueError('Bad bond string')
    
    return info


def _GetCXSmilesBondIdxs(smiles):
    '''Returns the atoms of each bond in the order of ChemAxon bond indexes
    
    Arguments:
        smiles (str): ChemAxon SMILES
    
    Returns:
        List[Tuple[int, int]]: indexes of the bonded atoms for each bond
    '''
    # split smiles to atoms and bonds
    boundaries = []
    i = 0 # SMILES letter index
    N = len(smiles)
    n_atoms = 0
    while i < N:
        if smiles[i] == '[':
            # bracket atom
            start = i
            while smiles[i] != ']':
                i += 1
            i += 1
            boundaries += [start, i]
            n_atoms += 1
        elif smiles[i] in ('B','C','N','O','S','P','F','I','b','c','n','o','s','p'):
            # organic subset
            add = 2 if smiles[i:i+2] in ('Cl', 'Br') else 1
            boundaries += [i, i+add]
            i += add
            n_atoms += 1
        else:
            # if that's bond info just continue
            i += 1
    boundaries += [len(smiles)]
    # analyze bonds
    bonds = []
    closures = {}
    branches = []
    for i in range(1, len(boundaries) - 1, 2):
        a_idx = int((i-1)/2)
        info = _ParseBond(smiles[boundaries[i]:boundaries[i+1]])
        # add closures
        for idx in info['closures']:
            if idx in closures:
                a_idx0 = closures.pop(idx)
                bonds.append( (a_idx0, a_idx) )
            else:
                closures[idx] = a_idx
        # branches
        N = info['branch_close']
        a_idx0 = None
        while N:
            N -= 1
            a_idx0 = branches.pop()
        if info['branch_open']:
            branches.append(a_idx if a_idx0 is None else a_idx0)
        # last bond
        if info['usual_bond'] and a_idx != n_atoms - 1:
            bonds.append( (a_idx if a_idx0 is None else a_idx0, a_idx + 1) )
    
    return bonds


def MolFromCXSmiles(smiles, params = None):
    '''Generates RDKit Mol from ChemAxon SMILES;
    fixes the bond index bug
    
    Arguments:
        smiles (str): ChemAxon SMILES
        params (Optional[Type[Chem.rdmolfiles.SmilesParserParams]]): SMILES
            parser parameters
    
    Returns:
        Type[Chem.Mol]: RDKit molecule
    '''
    # split to smiles and info
    ps = smiles.split('|')
    smiles = ps[0].strip()
    info = ps[1]
    # extract indexes of dative bonds
    idxs = re.search(r'C:(\d+\.\d+,*)+', info)
    if idxs:
        idxs = idxs.group(0)[2:].split(',')
        idxs = [[int(_) for _ in db.split('.')] for db in idxs]
    else:
        idxs = []
    # extract R groups
    Rs = {}
    match = re.search(r'\$(.*?)\$', info)
    if match:
        for idx, char in enumerate(match.group(1).split(';')):
            if char[:2] == '_R':
                Rs[idx] = int(char[2:])
    # get atom indexes
    bonds = _GetCXSmilesBondIdxs(smiles)
    DBs = []
    for a_idx, b_idx in idxs:
        i, j = bonds[b_idx]
        if i != a_idx:
            i, j = j, i
        DBs.append( (i, j) )
    # make mol
    ps = Chem.SmilesParserParams()
    ps.removeHs = False
    ps.sanitize = False
    mol = Chem.MolFromSmiles(smiles, params = ps)
    if mol is None:
        raise ValueError('Bad SMILES: not readable')
    # set R groups
    for idx, num in Rs.items():
        mol.GetAtomWithIdx(idx).SetIsotope(num)
    # make dative bonds
    Chem.SetBondStereoFromDirections(mol)
    CHIs = [Chem.ChiralType.CHI_TETRAHEDRAL_CCW, Chem.ChiralType.CHI_TETRAHEDRAL_CW]
    CTs = [Chem.rdchem.BondStereo.STEREOCIS, Chem.rdchem.BondStereo.STEREOTRANS]
    for i, j in DBs:
        # find needed stereo changes
        doubles = []
        for idx1, idx2 in [(i, j), (j, i)]:
            # atom properties
            a = mol.GetAtomWithIdx(idx1)
            # inversion of chiral ai and aj
            if a.GetChiralTag() in CHIs:
                ns = [_.GetOtherAtom(a).GetIdx() for _ in a.GetBonds()]
                if (len(a.GetNeighbors()) == 4 and not ns.index(idx2) % 2) or \
                   (len(a.GetNeighbors()) == 3 and ns.index(idx2) % 2):
                    a.SetChiralTag(CHIs[not CHIs.index(a.GetChiralTag())])
            # cis/trans double bonds
            bonds = [_ for _ in a.GetBonds() if _.GetOtherAtom(a).GetIdx() != idx2]
            for b in bonds:
                bs = b.GetStereo()
                if bs in CTs:
                    a1 = b.GetBeginAtom()
                    a2 = b.GetEndAtom()
                    n1_idx, n2_idx = b.GetStereoAtoms()
                    if n1_idx not in [_.GetIdx() for _ in a1.GetNeighbors()]:
                        n1_idx, n2_idx = n2_idx, n1_idx
                    doubles.append([a1.GetIdx(), a2.GetIdx(), n1_idx, n2_idx, bs])
        # make bond
        ed = Chem.EditableMol(mol)
        ed.RemoveBond(i, j)
        ed.AddBond(i, j, Chem.BondType.DATIVE)
        mol = ed.GetMol()
        # set stereo
        # (cis/trans labels can't be set before mol edit)
        for a1_idx, a2_idx, n1_idx, n2_idx, bs in doubles:
            bond = mol.GetBondBetweenAtoms(a1_idx, a2_idx)
            bond.SetStereoAtoms(n1_idx, n2_idx)
            bond.SetStereo(bs)
    mol = _NormaliseSandwiches(mol)
    Chem.SanitizeMol(mol)
    
    return mol


def _LabelDonors(mol):
    '''Adds the isotopic label to the atoms with a non-zero atom map number.
    A genuine isotope of a donor atom is kept next to the label. The molecule
    is changed in place
    
    Arguments:
        mol (Type[Chem.Mol]): RDKit molecule
    '''
    for atom in mol.GetAtoms():
        num = atom.GetAtomMapNum()
        if num:
            iso = atom.GetIsotope()
            if iso == num or (iso >= _LabelBase and iso % _LabelBase == num):
                continue # the field already holds the label
            atom.SetIsotope(num + _LabelBase*iso)


def MolFromSmiles(smiles):
    '''Generates RDKit molecule from RDKit or ChemAxon SMILES
    
    Arguments:
        smiles (str): RDKit or ChemAxon SMILES
    
    Returns:
        Type[Chem.Mol]: RDKit molecule
    
    Raises:
        ValueError: the SMILES cannot be read
    '''
    # read smiles with explicit Hs
    if '|' in smiles:
        mol = MolFromCXSmiles(smiles)
    else:
        mol = _ParseSmiles(smiles, removeHs = False)
    # RDKit returns None for an unreadable SMILES
    if mol is None:
        raise ValueError('Bad SMILES: not readable')
    _LabelDonors(mol)
    mol = Chem.RemoveHs(mol, sanitize = False)
    Chem.SanitizeMol(mol, _SanitizeFlags())
    _NormaliseFaces(mol)
    _AssignStereo(mol)
    
    return mol


def MolToSmiles(mol):
    '''Generates SMILES from RDKit molecule (so that one does not need
    to import rdkit in addition to mace)
    
    Arguments:
        mol (Type[Chem.Mol]): RDKit molecule
    
    Returns:
        str: SMILES of the molecule
    '''
    
    return _WriteSmiles(mol)


