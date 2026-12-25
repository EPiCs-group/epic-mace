'''Functions for introduction of monovalent substituents
preserving tetrahedral symmetry
'''

#%% Imports

from rdkit import Chem


#%% Functions

def _BondByDummies(mol, idx1, idx2):
    '''Creates A-B bond from fragments A-* and B-*
    
    Arguments:
        mol (Type[Chem.Mol]): RDKit molecule object
        idx1 (int): index of the first dummy atom
        idx2 (int): index of the second dummy atom
    
    Returns:
        Type[Chem.Mol]: RDKit molecule
    '''
    # prepare mol and atoms
    Chem.SetBondStereoFromDirections(mol)
    a1 = mol.GetAtomWithIdx(idx1).GetNeighbors()[0]
    a2 = mol.GetAtomWithIdx(idx2).GetNeighbors()[0]
    # chiral centers
    CHIs = [Chem.ChiralType.CHI_TETRAHEDRAL_CCW, Chem.ChiralType.CHI_TETRAHEDRAL_CW]
    for a, idx in [(a1, idx1), (a2, idx2)]:
        if a.GetChiralTag() in CHIs:
            ns = [_.GetOtherAtom(a).GetIdx() for _ in a.GetBonds()]
            if (len(a.GetNeighbors()) == 4 and not ns.index(idx) % 2) or \
               (len(a.GetNeighbors()) == 3 and ns.index(idx) % 2):
                a.SetChiralTag(CHIs[not CHIs.index(a.GetChiralTag())])
    # E/Z double bonds
    CT = [Chem.rdchem.BondStereo.STEREOCIS, Chem.rdchem.BondStereo.STEREOTRANS]
    bonds = []
    for a, idx, idx_n in [(a1, idx1, a2.GetIdx()), (a2, idx2, a1.GetIdx())]:
        bs = [b for b in a.GetBonds() if b.GetOtherAtom(a).GetIdx() != idx]
        for b in bs:
            if b.GetStereo() in CT:
                i1, i2 = b.GetStereoAtoms()
                if i1 == idx:
                    bonds.append( (b.GetBeginAtomIdx(), b.GetEndAtomIdx(), idx_n, i2, b.GetStereo()) )
                elif i2 == idx:
                    bonds.append( (b.GetBeginAtomIdx(), b.GetEndAtomIdx(), i1, idx_n, b.GetStereo()) )
    # edit mol
    ed = Chem.EditableMol(mol)
    ed.RemoveBond(a1.GetIdx(), idx1)
    ed.RemoveBond(a2.GetIdx(), idx2)
    ed.AddBond(a1.GetIdx(), a2.GetIdx(), Chem.BondType.SINGLE)
    mol = ed.GetMol()
    # edit bond stereo
    for a1_idx, a2_idx, i, j, bs in bonds:
        bond = mol.GetBondBetweenAtoms(a1_idx, a2_idx)
        bond.SetStereoAtoms(i, j)
        bond.SetStereo(bs)
    # The bond to the removed dummy carried one of the two direction marks of
    # the double bond. Without it RDKit drops the E/Z label when the molecule
    # is written or its stereo is re-perceived, so restore the marks from the
    # stereo label set above.
    if bonds:
        Chem.SetDoubleBondNeighborDirections(mol)
    Chem.SanitizeMol(mol)
    
    return mol


def _CheckSubs(Rs):
    '''Checks substituents' format
    
    Arguments:
        Rs (dict): substituent name => RDKit molecule
    '''
    for name, mol in Rs.items():
        if name[:1] != 'R' or not name[1:].isdigit():
            raise ValueError(f'Bad substituent\'s name: {name}')
        dummies = [_ for _ in mol.GetAtoms() if _.GetSymbol() == '*']
        smiles = Chem.MolToSmiles(mol)
        if len(dummies) != 1:
            raise ValueError(f'Bad {name} substituent: {smiles}\n Substituent must contain exactly one dummy atom')
        if len(dummies[0].GetNeighbors()) != 1:
            raise ValueError(f'Bad {name} substituent\'s SMILES: {smiles}\n Substituent\'s dummy must be bonded to exactly one atom by single bond')
        if str(dummies[0].GetBonds()[0].GetBondType()) != 'SINGLE':
            raise ValueError(f'Bad {name} substituent\'s SMILES: {smiles}\n Substituent\'s dummy must be bonded to exactly one atom by single bond')
    
    return None


def _FindSites(mol):
    '''Finds R-sites of the molecule: dummy or hydrogen atoms with isotopic
    labels that are not donor atoms
    
    Arguments:
        mol (Type[Chem.Mol]): RDKit molecule object
    
    Returns:
        List[Tuple[int, str]]: index of the atom and the name of the
            substituent ("R1", "R2", etc.) for each site
    '''
    sites = []
    for atom in mol.GetAtoms():
        if atom.GetAtomicNum() in (0, 1) and atom.GetIsotope() and not atom.GetAtomMapNum():
            if 'DATIVE' not in [str(_.GetBondType()) for _ in atom.GetBonds()]:
                sites.append( (atom.GetIdx(), f'R{atom.GetIsotope()}') )
    
    return sites


def AddSubsToMol(mol, Rs):
    '''Adds substituents to the molecule
    
    Arguments:
        mol (Type[Chem.Mol]): RDKit molecule object, containing dummy atoms
            with non-zero isotopic labels corresponding to substituents numbers
            ([1*] <=> R1, [2*] <=> R2, etc.)
        Rs (dict): substituent name => RDKit molecule. Substituents names are
            "R1", "R2", etc. RDKit molecule must contain one single-bonded dummy atom,
            e.g. Chem.MolFromSmiles('[*]OC') for the methoxy group
    
    Returns:
        Type[Chem.Mol]: RDKit molecule
    '''
    # check Rs
    _CheckSubs(Rs)
    # get number and type of Rs
    needed_Rs = _FindSites(mol)
    # mark the origin of atoms (used for the reference atom numbering)
    mol = Chem.Mol(mol)
    for atom in mol.GetAtoms():
        atom.SetIntProp('_MACE_core', atom.GetIdx())
    # check Rs existence
    absent = set([_[1] for _ in needed_Rs]).difference(set(Rs.keys()))
    if absent:
        addend = 's' if len(absent) > 1 else ''
        absent = ', '.join(sorted(absent))
        raise ValueError(f'No {absent} substituent{addend} found in list of Rs')
    # add Rs
    drop = []
    for site, (idx1, R) in enumerate(needed_Rs):
        sub = Chem.Mol(Rs[R])
        for atom in sub.GetAtoms():
            atom.SetIntProp('_MACE_site', site)
            atom.SetIntProp('_MACE_sub', atom.GetIdx())
        # index of the dummy atom of sub in the combined molecule
        idx2 = mol.GetNumAtoms() + [atom.GetSymbol() for atom in sub.GetAtoms()].index('*')
        mol = Chem.CombineMols(mol, sub)
        # create bond
        mol = _BondByDummies(mol, idx1, idx2)
        mol.GetAtomWithIdx(idx1).SetIsotope(0)
        mol.GetAtomWithIdx(idx2).SetIsotope(0)
        drop += [idx1, idx2]
    # remove dummies
    ed = Chem.EditableMol(mol)
    for idx in sorted(drop, reverse = True):
        ed.RemoveAtom(idx)
    mol = ed.GetMol()
    Chem.SanitizeMol(mol)
    # remove Hs since some subs can be hydrogens
    mol = Chem.RemoveHs(mol)
    
    return mol


