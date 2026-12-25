'''Reproducible atom numbering and the family code of a stereomer

The order of atoms in a :class:`mace.Complex` is the order of the canonical
SMILES of that one stereomer: it changes with the stereomer, with the
substituents, and with the way the input was written. This module defines
an order that does not, and a code of the stereomer in that order.

Template (:class:`Template`)
    The heavy-atom graph of a complex in the reference order: the central
    atom, the donor atoms, the other atoms of the core ligand by ligand, and
    the atoms of the substituents site by site. For a complex built from a
    core with substituents (:meth:`Template.FromCore`) the core atoms have
    the same numbers in every member of the family.

Family code (:func:`_Assign`)
    The positions of the donor atoms listed in the template order, followed
    by the parities of the stereocentres and of the double bonds of the
    ligands relative to the template numbers. Out of all ways to map the
    template onto the stereomer (graph symmetry) and all proper rotations of
    the coordination polyhedron the smallest code is taken, so the code is a
    canonical name of the stereomer, and the mapping that gives it is its
    atom numbering. The code is an EPiC-MACE convention: it is neither an
    IUPAC descriptor nor a part of any exchange format.

Temporary labels (atom map numbers of donor atoms and the isotopes copied
from them) are removed before any comparison of graphs.
'''

#%% Imports

import warnings

from rdkit import Chem

from ._smiles_parsing import _SanitizeFlags, _GenuineIsotope


#%% Parameters

# maximal number of mappings of the template onto a complex that are compared
_MaxMatches = 200000

_CCW = Chem.ChiralType.CHI_TETRAHEDRAL_CCW
_CW = Chem.ChiralType.CHI_TETRAHEDRAL_CW
_CisLabels = (Chem.BondStereo.STEREOZ, Chem.BondStereo.STEREOCIS)
_TransLabels = (Chem.BondStereo.STEREOE, Chem.BondStereo.STEREOTRANS)

_PropCore = '_MACE_core'
_PropSite = '_MACE_site'
_PropSub = '_MACE_sub'


#%% Support functions

def _StripLabels(mol):
    '''Returns a copy of the molecule without donor labels: atom map numbers
    and the isotopes that repeat them'''
    mol = Chem.Mol(mol)
    for atom in mol.GetAtoms():
        if atom.GetAtomMapNum():
            mass = _GenuineIsotope(atom)
            atom.SetAtomMapNum(0)
            atom.SetIsotope(mass)
    
    return mol


def _MatchGraph(mol):
    '''Returns the graph of the complex used for comparison: without donor
    labels and with the same normalization of resonance structures as in
    the comparison of complexes (Complex._SetComparison): coordinated
    carbenes and carboxylates bound by both oxygens are made symmetric.
    The order of atoms is kept.'''
    try:
        graph = Chem.Mol(mol)
        Chem.Kekulize(graph, clearAromaticFlags = True)
        for i, j, k in graph.GetSubstructMatches(Chem.MolFromSmarts('[*]<-[C-]=[N+]')):
            if graph.GetAtomWithIdx(j).GetFormalCharge() != -1 or \
               graph.GetAtomWithIdx(k).GetFormalCharge() != 1:
                continue
            graph.GetAtomWithIdx(j).SetFormalCharge(0)
            graph.GetAtomWithIdx(k).SetFormalCharge(0)
            graph.GetBondBetweenAtoms(j, k).SetBondType(Chem.BondType.SINGLE)
        for i, j, k in graph.GetSubstructMatches(Chem.MolFromSmarts('[O-]C=[O]')):
            if graph.GetAtomWithIdx(i).GetAtomMapNum() and \
               graph.GetAtomWithIdx(k).GetAtomMapNum() and \
               graph.GetBondBetweenAtoms(j, k).GetBondType() == Chem.BondType.DOUBLE:
                graph.GetAtomWithIdx(j).SetFormalCharge(1)
                graph.GetAtomWithIdx(k).SetFormalCharge(-1)
                graph.GetBondBetweenAtoms(j, k).SetBondType(Chem.BondType.SINGLE)
        Chem.SanitizeMol(graph, _SanitizeFlags())
    except (ValueError, RuntimeError):
        graph = Chem.Mol(mol)
    
    return _StripLabels(graph)


def _Encode(graph):
    '''Returns a copy of the graph for matching: RDKit compares elements
    and bond types, and the charge and the number of hydrogens of an atom
    are compared through the isotope field'''
    graph = Chem.Mol(graph)
    for atom in graph.GetAtoms():
        atom.SetIsotope(1 + atom.GetTotalNumHs() + 20*(atom.GetFormalCharge() + 8)
                        + 400*atom.GetIsotope())
    
    return graph


def _Ranks(mol):
    '''Canonical ranks of atoms that do not depend on stereochemistry'''

    return list(Chem.CanonicalRankAtoms(mol, breakTies = True,
                                        includeChirality = False))


def _PermSign(seq):
    '''Sign of the permutation that sorts the sequence'''
    seq = list(seq)
    sign = 1
    for i in range(len(seq)):
        for j in range(i + 1, len(seq)):
            if seq[i] > seq[j]:
                sign = -sign

    return sign


def _FindCA(mol):
    '''Index of the central atom: the acceptor of the dative bonds'''
    idxs = set(b.GetEndAtomIdx() for b in mol.GetBonds()
               if b.GetBondType() == Chem.BondType.DATIVE)
    if len(idxs) != 1:
        raise ValueError('Bad molecule: exactly one acceptor of dative bonds (central atom) is required')

    return idxs.pop()


def _CoreOrder(mol, skip = ()):
    '''Reference order of the atoms of a complex or of a core

    Arguments:
        mol (Type[Chem.Mol]): molecule without donor labels;
        skip (Iterable[int]): atoms to leave out (R-sites of a core)

    Returns:
        Tuple[List[int], List[str], List[int], List[int]]: indexes of atoms
            in the reference order, their kinds ("CA", "donor", "core"),
            the numbers of their ligands (-1 for the central atom), and the
            canonical ranks of all atoms
    '''
    ranks = _Ranks(mol)
    idx_CA = _FindCA(mol)
    CA = mol.GetAtomWithIdx(idx_CA)
    donors = sorted([a.GetIdx() for a in CA.GetNeighbors()], key = lambda i: ranks[i])
    # ligands: what is left without the central atom
    ed = Chem.RWMol(mol)
    for i in donors:
        ed.RemoveBond(i, idx_CA)
    ligand = {}
    for frag in Chem.GetMolFrags(ed):
        ds = [donors.index(i) for i in frag if i in donors]
        if not ds:
            continue
        for i in frag:
            ligand[i] = min(ds)
    numbers = {n: k for k, n in enumerate(sorted(set(ligand.values())))}
    ligand = {i: numbers[n] for i, n in ligand.items()}
    skip = set(skip)
    rest = [i for i in ligand if i not in donors and i not in skip]
    rest.sort(key = lambda i: (ligand[i], ranks[i]))
    order = [idx_CA] + donors + rest
    kinds = ['CA'] + ['donor']*len(donors) + ['core']*len(rest)
    ligands = [-1] + [ligand[i] for i in donors + rest]

    return order, kinds, ligands, ranks


#%% Template

class Template():
    '''Reference numbering of the atoms of a complex

    Attributes:
        ref (Type[Chem.Mol]): the complex without hydrogens (hydride donors
            and centroids of haptic ligands are atoms) and without donor
            labels, atoms in the reference order;
        kinds (List[str]): "CA", "donor", "core" or "sub" for each atom;
        ligands (List[int]): number of the ligand of each atom
            (-1: central atom);
        sites (List[dict]): substituents in the order of their sites:
            "R" (label, e.g. "R1"), "parent" (number of the core atom that
            bears the substituent), "atoms" (numbers of the atoms of the
            substituent; empty if the substituent is a hydrogen);
        n_heavy_core (int): number of atoms that are not atoms of
            substituents; they come first.
    '''

    scheme = 'template-1'

    def __init__(self, ref, kinds, ligands, sites = None):
        self.ref = ref
        self._query = _Encode(ref)
        self.kinds = list(kinds)
        self.ligands = list(ligands)
        self.sites = list(sites) if sites else []
        self.n_heavy_core = len([k for k in self.kinds if k != 'sub'])
        self.donors = [i for i, k in enumerate(self.kinds) if k == 'donor']


    @classmethod
    def FromMol(cls, mol):
        '''Template of a complex without substituents: all atoms are core

        Arguments:
            mol (Type[Chem.Mol]): complex (without hydrogens)

        Returns:
            Type[Template]: template
        '''
        graph = _MatchGraph(mol)
        order, kinds, ligands, _ = _CoreOrder(graph)
        ref = Chem.RenumberAtoms(graph, order)

        return cls(ref, kinds, ligands)


    @classmethod
    def FromCore(cls, core, Rs):
        '''Adds substituents to the core and returns the complex with its
        template. The atoms of the core get the same numbers whatever the
        substituents are.

        Arguments:
            core (Type[Chem.Mol]): complex with R-sites: dummy atoms with
                isotopic labels ([1*] is R1), see :func:`mace.AddSubsToMol`;
            Rs (dict): substituent name => RDKit molecule, as in
                :func:`mace.AddSubsToMol`

        Returns:
            Tuple[Type[Chem.Mol], Type[Template]]: the substituted complex
                (argument for :func:`mace.ComplexFromMol`) and its template
                (argument for :meth:`mace.Complex.SetTemplate`)
        '''
        from ._substituents import AddSubsToMol, _FindSites
        found = _FindSites(core)
        stripped = _MatchGraph(core)
        order, kinds, ligands, ranks = _CoreOrder(stripped, skip = [i for i, R in found])
        number = {idx: n for n, idx in enumerate(order)}
        mol = AddSubsToMol(core, Rs)
        # order of atoms inside each substituent: by the distance from the
        # core, then by the canonical rank
        sub_ranks = {}
        for R, sub in Rs.items():
            dummy = [a.GetIdx() for a in sub.GetAtoms() if a.GetAtomicNum() == 0][0]
            dist = Chem.GetDistanceMatrix(sub)[dummy]
            sub_ranks[R] = [(dist[i], r) for i, r in enumerate(_Ranks(sub))]
        # atoms of the product by origin
        origin = {}
        subs = {}
        for atom in mol.GetAtoms():
            if atom.HasProp(_PropCore):
                origin[atom.GetIdx()] = number[atom.GetIntProp(_PropCore)]
            elif atom.HasProp(_PropSite):
                k = atom.GetIntProp(_PropSite)
                subs.setdefault(k, []).append( (atom.GetIntProp(_PropSub), atom.GetIdx()) )
            else:
                raise RuntimeError('Substituted complex contains an atom of unknown origin')
        if sorted(origin.values()) != list(range(len(order))):
            raise ValueError('Bad core: an atom of the core is lost on substitution (is a hydrogen atom of the core written explicitly?)')
        # sites in the order of the canonical ranks of their dummies
        sites = []
        new_order = [None]*len(order)
        for idx, n in origin.items():
            new_order[n] = idx
        ks = sorted(range(len(found)), key = lambda k: ranks[found[k][0]])
        for k in ks:
            idx_dummy, R = found[k]
            parent = stripped.GetAtomWithIdx(idx_dummy).GetNeighbors()[0].GetIdx()
            atoms = sorted(subs.get(k, []), key = lambda x: sub_ranks[R][x[0]])
            n0 = len(new_order)
            new_order += [idx for i, idx in atoms]
            kinds += ['sub']*len(atoms)
            ligands += [ligands[number[parent]]]*len(atoms)
            sites.append({'R': R, 'parent': number[parent],
                          'atoms': list(range(n0, n0 + len(atoms)))})
        ref = Chem.RenumberAtoms(_MatchGraph(mol), new_order)
        for atom in ref.GetAtoms():
            for prop in (_PropCore, _PropSite, _PropSub):
                atom.ClearProp(prop)
        for atom in mol.GetAtoms():
            for prop in (_PropCore, _PropSite, _PropSub):
                atom.ClearProp(prop)

        return mol, cls(ref, kinds, ligands, sites)


    def GetMatches(self, mol):
        '''Finds all mappings of the template onto the complex

        Arguments:
            mol (Type[Chem.Mol]): complex (without hydrogens)

        Returns:
            Tuple[list, bool]: mappings (index of an atom of the complex for
                each atom of the template) and the flag showing that their
                list is complete
        '''
        if mol.GetNumAtoms() != self.ref.GetNumAtoms() or \
           mol.GetNumBonds() != self.ref.GetNumBonds():
            return [], True
        target = _Encode(_MatchGraph(mol))
        matches = target.GetSubstructMatches(self._query, uniquify = False,
                                             useChirality = False,
                                             maxMatches = _MaxMatches)

        return list(matches), len(matches) < _MaxMatches


#%% Stereo features of a complex

def _TetrahedralCentres(mol3D):
    '''Stereocentres of the ligands

    Arguments:
        mol3D (Type[Chem.Mol]): complex with hydrogens

    Returns:
        List[Tuple[int, int, List[int]]]: index of the atom, sign of its
            chiral tag, and its neighbours in the order of bonds
    '''
    centres = []
    for atom in mol3D.GetAtoms():
        tag = atom.GetChiralTag()
        if tag not in (_CCW, _CW):
            continue
        ns = [b.GetOtherAtomIdx(atom.GetIdx()) for b in atom.GetBonds()]
        centres.append( (atom.GetIdx(), 1 if tag == _CCW else -1, ns) )

    return centres


def _DoubleBonds(mol):
    '''Double bonds with defined configuration

    Arguments:
        mol (Type[Chem.Mol]): complex

    Returns:
        List[tuple]: indexes of the two atoms, the neighbours of each of
            them (without the other one), the two atoms that the label
            refers to, and the label (1: cis, -1: trans)
    '''
    bonds = []
    for b in mol.GetBonds():
        stereo = b.GetStereo()
        if stereo in _CisLabels:
            label = 1
        elif stereo in _TransLabels:
            label = -1
        else:
            continue
        refs = list(b.GetStereoAtoms())
        if len(refs) != 2:
            continue
        i, j = b.GetBeginAtomIdx(), b.GetEndAtomIdx()
        ns_i = [a.GetIdx() for a in b.GetBeginAtom().GetNeighbors() if a.GetIdx() != j]
        ns_j = [a.GetIdx() for a in b.GetEndAtom().GetNeighbors() if a.GetIdx() != i]
        bonds.append( (i, j, ns_i, ns_j, refs, label) )

    return bonds


#%% Assignment

def _FormatCode(geom, code):
    '''Text of the family code'''
    if code is None:
        return None
    pos, tet, dbl = code
    sep = '' if max(pos) < 10 else '.'
    text = f'{geom}:' + sep.join(str(p) for p in pos)
    if tet or dbl:
        text += '|' + ','.join(f'{n}{"+" if s > 0 else "-"}' for n, s in tet)
    if dbl:
        text += '|' + ','.join(f'{i}={j}{"c" if s > 0 else "t"}' for i, j, s in dbl)

    return text


def _Assign(X, template):
    '''Finds the numbering of atoms and the family code of the complex

    Arguments:
        X (Type[Complex]): complex;
        template (Type[Template]): its template

    Returns:
        dict: "match" (index of the atom of the complex for each atom of
            the template), "code" and "mirror" (codes of the complex and of
            its mirror image as tuples, None if the positions of donor atoms
            are not defined), "codes" (all codes of the complex: one for
            each symmetry-distinct mapping of the template, the first one is
            "code"), "complete" (False if not all mappings were
            compared: the code may be not canonical), "equivalent" (groups
            of template numbers that a symmetry of the stereomer swaps)
    '''
    matches, complete = template.GetMatches(X.mol)
    if not matches:
        raise ValueError('The template does not describe this complex: their graphs differ')
    if not complete:
        warnings.warn('The complex has too many symmetry-equivalent numberings; '
                      'not all of them were compared, so its atom numbering '
                      'and family code may differ from those of the same '
                      'stereomer built from another input')
    N = X.mol.GetNumAtoms()
    labelled = not X.err_init
    labels = dict(X._DAs)
    EqOrs = X._EqOrs[X.geom]
    EqOrsInv = X._EqOrs.get('enant' + X.geom, EqOrs)
    n_rot = len(EqOrs[1])
    centres = _TetrahedralCentres(X.mol3D)
    bonds = _DoubleBonds(X.mol)
    best = None
    ties = []
    best_mirror = None
    codes = set()
    for match in matches:
        number = {idx: n for n, idx in enumerate(match)}
        # hydrogens come after all other neighbours
        key = lambda idx: number[idx] if idx < N else N + idx
        tet = []
        for idx, sign, ns in centres:
            tet.append( (number[idx], sign*_PermSign([key(n) for n in ns])) )
        tet = tuple(sorted(tet))
        dbl = []
        for i, j, ns_i, ns_j, refs, label in bonds:
            for ns in (ns_i, ns_j):
                if min(ns, key = key) not in refs:
                    label = -label
            ni, nj = sorted([number[i], number[j]])
            dbl.append( (ni, nj, label) )
        dbl = tuple(sorted(dbl))
        tet_inv = tuple((n, -s) for n, s in tet)
        if labelled:
            ls = [labels[match[d]] for d in template.donors]
            pos = min(tuple(EqOrs[l][r] for l in ls) for r in range(n_rot))
            pos_inv = min(tuple(EqOrsInv[l][r] for l in ls) for r in range(n_rot))
        else:
            pos = pos_inv = ()
        code = (pos, tet, dbl)
        mirror = (pos_inv, tet_inv, dbl)
        codes.add(code)
        if best is None or code < best:
            best, ties = code, [match]
        elif code == best:
            ties.append(match)
        if best_mirror is None or mirror < best_mirror:
            best_mirror = mirror
    chosen = min(ties)
    # atoms that a symmetry of the stereomer swaps
    number = {idx: n for n, idx in enumerate(chosen)}
    group = list(range(N))
    def find(i):
        while group[i] != i:
            group[i] = group[group[i]]
            i = group[i]
        return i
    for match in ties:
        for n, idx in enumerate(match):
            a, b = find(n), find(number[idx])
            if a != b:
                group[max(a, b)] = min(a, b)
    orbits = {}
    for n in range(N):
        orbits.setdefault(find(n), []).append(n)
    equivalent = [ns for ns in orbits.values() if len(ns) > 1]

    return {'match': list(chosen),
            'code': best if labelled else None,
            'mirror': best_mirror if labelled else None,
            'codes': sorted(codes) if labelled else [],
            'complete': complete,
            'equivalent': equivalent}


def _OutputOrder(X, template, match):
    '''Order of the atoms of the complex with hydrogens

    Arguments:
        X (Type[Complex]): complex;
        template (Type[Template]): its template;
        match (List[int]): index of the atom of the complex for each atom
            of the template

    Returns:
        Tuple[List[int], dict]: indexes of the atoms of mol3D in the output
            order, and the description of the order: "n_core" (number of
            atoms of the core with its hydrogens, their numbers are the same
            in all members of a family), "n_donors", "sites" (label and
            atom numbers for each substituent), "ambiguous" (numbers of
            hydrogens of a site that cannot be told from other hydrogens of
            the same atom)
    '''
    mol3D = X.mol3D
    N = X.mol.GetNumAtoms()
    def hydrogens(idx):
        hs = [a.GetIdx() for a in mol3D.GetAtomWithIdx(idx).GetNeighbors()
              if a.GetIdx() >= N]
        return sorted(hs)
    # hydrogens of the core atoms that stand for a substituent
    n_site_Hs = {}
    for site in template.sites:
        if not site['atoms']:
            n_site_Hs[site['parent']] = n_site_Hs.get(site['parent'], 0) + 1
    core = [n for n, kind in enumerate(template.kinds) if kind != 'sub']
    order = [match[n] for n in core]
    site_Hs = {}
    ambiguous_parents = set()
    for n in core:
        hs = hydrogens(match[n])
        k = n_site_Hs.get(n, 0)
        if k > len(hs):
            raise RuntimeError('The template does not match the hydrogens of the complex')
        fixed = hs[:len(hs) - k]
        order += fixed
        site_Hs[n] = hs[len(hs) - k:]
        if k and (fixed or k > 1):
            ambiguous_parents.add(n)
    n_core = len(order)
    sites = []
    ambiguous = []
    for site in template.sites:
        n0 = len(order)
        if site['atoms']:
            order += [match[n] for n in site['atoms']]
            for n in site['atoms']:
                order += hydrogens(match[n])
        else:
            order.append(site_Hs[site['parent']].pop(0))
            if site['parent'] in ambiguous_parents:
                ambiguous.append(n0)
        sites.append({'R': site['R'], 'atoms': list(range(n0, len(order)))})
    if sorted(order) != list(range(mol3D.GetNumAtoms())):
        raise RuntimeError('Atom numbering failed: the order is not a permutation of atoms')
    info = {'n_core': n_core, 'n_donors': len(template.donors),
            'sites': sites, 'ambiguous': ambiguous}

    return order, info
