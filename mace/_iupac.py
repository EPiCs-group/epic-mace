'''IUPAC stereodescriptors of the coordination centre

The module assigns the descriptors of Section IR-9.3 of the IUPAC
Recommendations 2005 ("Red Book": N. G. Connelly, T. Damhus, R. M. Hartshorn,
A. T. Hutton, Nomenclature of Inorganic Chemistry, RSC Publishing, 2005) to a
stereomer described by the positions of its donor atoms:

Polyhedral symbol (IR-9.3.2.1)
    SP-4, OC-6, T-4, TBPY-5 and SPY-5.

Priority numbers of the donor atoms (IR-9.3.5.2)
    The CIP sequence rules 1 (atomic number) and 2 (mass number) are applied
    to the digraph that starts at the central atom (:class:`_Digraph`).
    Donor atoms that the rules do not separate keep equal numbers. A number
    is never derived from a canonical rank of the atom.

Priming convention (IR-9.3.5.3)
    :func:`_PrimeGroups`.

Configuration index (IR-9.3.3.3 for SP-4, IR-9.3.3.4 for OC-6, IR-9.3.3.5
for SPY-5, IR-9.3.3.6 for TBPY-5) and chirality symbol (C/A: IR-9.3.4.4 -
IR-9.3.4.8; R/S of T-4: IR-9.3.4.2)
    :func:`_IndexSP4`, :func:`_IndexOC6`, :func:`_IndexT4`,
    :func:`_IndexTBPY5`, :func:`_IndexSPY5`.

Skew-line symbol (IR-9.3.4.11 - IR-9.3.4.13)
    :func:`_SkewLine`: only tris(bidentate) and cis-bis(bidentate)
    octahedral complexes.

Stereodescriptors of the ligands
    :func:`_LigandDescriptors`: CIP labels of the stereocentres and double
    bonds of the coordinated ligands.

The descriptors are computed from the intended positions of the donor atoms
(the vertices of the ideal polyhedron), or from the coordinates of a
conformer to verify that the generated structure has the intended
configuration.

Deviations from the Red Book and conventions of EPiC-MACE are listed in
docs/source/iupac.rst.
'''

#%% Imports

import itertools
from functools import cmp_to_key

import numpy as np
from rdkit import Chem

from ._sandwich import _FindUnits, _GetFace, _Substituted, _Outer
from ._smiles_parsing import _SingleBondCopy, _SanitizeFlags, _GenuineIsotope

try:
    from rdkit.Chem import rdCIPLabeler
except ImportError: # RDKit before 2020.09
    rdCIPLabeler = None


#%% Parameters

_Polyhedra = {'OH': ('OC-6', 6), 'SP': ('SP-4', 4), 'TET': ('T-4', 4),
              'TBP': ('TBPY-5', 5), 'SPY': ('SPY-5', 5)}

# maximal number of nodes of the digraph of one complex
_MaxNodes = 200000
# maximal number of symmetry operations of one ligand that are examined
_MaxAutomorphisms = 20000
# two donor atoms are trans if the angle between them exceeds this value
_TransAngle = 135.0
# the least angle between the axial bonds of a trigonal bipyramid, and the
# largest bond angle of a tetrahedron
_AxisAngle = 150.0

_PT = Chem.GetPeriodicTable()

Reference = 'IUPAC Recommendations 2005 (Red Book), Section IR-9.3'


class _Unassigned(Exception):
    '''The descriptor (or a part of it) cannot be assigned; the message is
    the reason given to the user'''


#%% Graph of the complex

class _Graph():
    '''Constitution of the complex for the assignment of priorities:
    elements, mass numbers, hydrogens and bond orders. Bond orders and
    charges of delocalized fragments of a ligand (carboxylate, acac, ...)
    are made independent of the choice of its resonance structure, aromatic
    bonds have the order 1.5, a dative bond has the order 1.'''

    def __init__(self, mol, idx_CA):
        self.mol = mol
        self.CA = idx_CA
        self.N = mol.GetNumAtoms()
        self.Z = [a.GetAtomicNum() for a in mol.GetAtoms()]
        self.isotope = [_GenuineIsotope(a) for a in mol.GetAtoms()]
        self.mass = [float(iso) if iso else round(_PT.GetAtomicWeight(z), 3) if z else 0.0
                     for iso, z in zip(self.isotope, self.Z)]
        self.Hs = [a.GetTotalNumHs() for a in mol.GetAtoms()]
        self.charge = [float(a.GetFormalCharge()) for a in mol.GetAtoms()]
        self.nbrs = [dict() for _ in range(self.N)]
        for b in mol.GetBonds():
            i, j = b.GetBeginAtomIdx(), b.GetEndAtomIdx()
            order = self._Order(b)
            self.nbrs[i][j] = order
            self.nbrs[j][i] = order
        self.donors = sorted(self.nbrs[idx_CA])
        self.ligands = self._Ligands()
        self._FreeLigandBonds()
        self.classes = self._Classes()


    @staticmethod
    def _Order(bond):
        if bond.GetBondType() == Chem.BondType.DATIVE:
            return 1.0
        return float(bond.GetBondTypeAsDouble())


    def _Ligands(self):
        '''Atoms of each ligand (sorted lists), ordered by the first atom'''
        seen = {self.CA}
        ligands = []
        for start in range(self.N):
            if start in seen:
                continue
            ligand, stack = [], [start]
            seen.add(start)
            while stack:
                i = stack.pop()
                ligand.append(i)
                for j in self.nbrs[i]:
                    if j not in seen:
                        seen.add(j)
                        stack.append(j)
            ligands.append(sorted(ligand))

        return ligands


    def _FreeLigandBonds(self):
        '''Takes the bond orders and charges from the ligands without the
        central atom, so that chelate rings are not perceived as aromatic,
        and removes the arbitrary choice of the Lewis structure of charged
        delocalized fragments: if a conjugated fragment has atoms of one
        kind (element, hydrogens, number of neighbours) with different
        formal charges (O=C-[O-], [n-] and n of a porphyrin, N and [N+] of
        a carbene), the charge is spread over the fragment and all its
        conjugated bonds get the order 1.5'''
        try:
            free = Chem.RWMol(self.mol)
            Chem.Kekulize(free, clearAromaticFlags = True)
            free.RemoveAtom(self.CA)
            free = free.GetMol()
            Chem.SanitizeMol(free, _SanitizeFlags())
        except (ValueError, RuntimeError):
            return
        back = [i for i in range(self.N) if i != self.CA]
        for b in free.GetBonds():
            i, j = back[b.GetBeginAtomIdx()], back[b.GetEndAtomIdx()]
            self.nbrs[i][j] = self.nbrs[j][i] = self._Order(b)
        # delocalized fragments
        conj = [b for b in free.GetBonds() if b.GetIsConjugated() or b.GetIsAromatic()]
        root = list(range(free.GetNumAtoms()))
        def find(i):
            while root[i] != i:
                root[i] = root[root[i]]
                i = root[i]
            return i
        for b in conj:
            root[find(b.GetBeginAtomIdx())] = find(b.GetEndAtomIdx())
        parts = {}
        for b in conj:
            parts.setdefault(find(b.GetBeginAtomIdx()), set()).update(
                (b.GetBeginAtomIdx(), b.GetEndAtomIdx()))
        blind = set()
        for key, atoms in parts.items():
            kinds = {}
            for idx in atoms:
                a = free.GetAtomWithIdx(idx)
                kinds.setdefault((a.GetAtomicNum(), _GenuineIsotope(a), a.GetTotalNumHs(),
                                  a.GetDegree()), set()).add(a.GetFormalCharge())
            if not [1 for charges in kinds.values() if len(charges) > 1]:
                continue
            blind.add(key)
            charge = sum(free.GetAtomWithIdx(idx).GetFormalCharge() for idx in atoms)
            for idx in atoms:
                self.charge[back[idx]] = round(charge/len(atoms), 4)
        for b in conj:
            if find(b.GetBeginAtomIdx()) in blind:
                i, j = back[b.GetBeginAtomIdx()], back[b.GetEndAtomIdx()]
                self.nbrs[i][j] = self.nbrs[j][i] = 1.5


    def _Classes(self):
        '''Classes of constitutionally equivalent atoms: refinement of the
        atom invariants by the classes of the neighbours'''
        inv = [(self.Z[i], self.isotope[i], self.Hs[i], self.charge[i],
                len(self.nbrs[i]), i == self.CA) for i in range(self.N)]
        ids = {v: k for k, v in enumerate(sorted(set(inv)))}
        cls = [ids[v] for v in inv]
        for _ in range(self.N):
            inv = [(cls[i], tuple(sorted((order, cls[j]) for j, order in self.nbrs[i].items())))
                   for i in range(self.N)]
            ids = {v: k for k, v in enumerate(sorted(set(inv)))}
            new = [ids[v] for v in inv]
            if len(ids) == len(set(cls)):
                break
            cls = new

        return cls


#%% Sequence rules

class _Node():
    __slots__ = ('atom', 'z', 'mass', 'parent', 'path', 'kids')

    def __init__(self, atom, z, mass, parent, path):
        self.atom = atom     # index of the atom; None for a duplicate atom and for a hydrogen
        self.z = z
        self.mass = mass
        self.parent = parent # index of the preceding atom
        self.path = path     # atoms from the central atom to this one
        self.kids = None


class _Digraph():
    '''Hierarchical digraph of the complex with the central atom as the
    root. A branch ends with a duplicate atom where it closes a ring. An
    atom with multiple bonds gets duplicate atoms; if a bond order is not
    an integer (aromatic or delocalized bonds), the duplicate atom has the
    mean atomic number of the atoms that bear the double bond in the
    resonance structures, as in the example of a coordinated pyridine in
    IR-9.3.5.2.'''

    def __init__(self, graph):
        self.G = graph
        self.n_nodes = 0
        self._memo = {}


    def Donor(self, idx):
        '''Branch of a donor atom'''
        G = self.G

        return self._New(idx, G.Z[idx], G.mass[idx], G.CA, frozenset((G.CA, idx)))


    def _New(self, atom, z, mass, parent, path):
        self.n_nodes += 1
        if self.n_nodes > _MaxNodes:
            raise _Unassigned('the ligands are too large for the ranking of the donor atoms')

        return _Node(atom, round(z, 4), round(mass, 3), parent, path)


    def _Kids(self, node):
        '''Substituents of a node in the order of decreasing priority'''
        if node.kids is not None:
            return node.kids
        kids = []
        if node.atom is not None:
            G, i = self.G, node.atom
            for j, order in G.nbrs[i].items():
                if j == node.parent:
                    continue
                if j in node.path:
                    kids.append(self._New(None, G.Z[j], G.mass[j], i, None))
                else:
                    kids.append(self._New(j, G.Z[j], G.mass[j], i, node.path | {j}))
            for _ in range(G.Hs[i]):
                kids.append(self._New(None, 1, 1.008, i, None))
            # duplicate atoms
            extra = [(j, order - 1) for j, order in G.nbrs[i].items() if order > 1.0001]
            if extra:
                total = sum(x for j, x in extra)
                if all(abs(x - round(x)) < 0.0001 for j, x in extra):
                    for j, x in extra:
                        for _ in range(int(round(x))):
                            kids.append(self._New(None, G.Z[j], G.mass[j], i, None))
                else:
                    z = sum(G.Z[j]*x for j, x in extra)/total
                    mass = sum(G.mass[j]*x for j, x in extra)/total
                    for _ in range(max(1, int(total + 0.0001))):
                        kids.append(self._New(None, z, mass, i, None))
            kids.sort(key = cmp_to_key(self.Compare), reverse = True)
        node.kids = kids

        return kids


    def Compare(self, a, b):
        '''Returns 1 if the branch a has the higher priority than the
        branch b, -1 if lower, 0 if the rules 1 and 2 do not separate them'''
        key = (id(a), id(b))
        if key not in self._memo:
            result = self._Explore(a, b, 'z') or self._Explore(a, b, 'mass')
            self._memo[key] = result
            self._memo[(id(b), id(a))] = -result

        return self._memo[key]


    def _Explore(self, a, b, attr):
        '''Compares two branches sphere by sphere'''
        va, vb = getattr(a, attr), getattr(b, attr)
        if va != vb:
            return 1 if va > vb else -1
        la, lb = [a], [b]
        while True:
            na, nb = [], []
            for x, y in zip(la, lb):
                kx = self._Kids(x) if x is not None else []
                ky = self._Kids(y) if y is not None else []
                n = max(len(kx), len(ky))
                kx = kx + [None]*(n - len(kx))
                ky = ky + [None]*(n - len(ky))
                for p, q in zip(kx, ky):
                    vp = getattr(p, attr) if p is not None else 0
                    vq = getattr(q, attr) if q is not None else 0
                    if vp != vq:
                        return 1 if vp > vq else -1
                na += kx
                nb += ky
            if not [x for x in na + nb if x is not None and x.atom is not None]:
                return 0
            la, lb = na, nb


def _StereoRanks(mol):
    '''Canonical ranks of the atoms of the complex without donor labels,
    without and with the stereochemistry of the ligands; they are used only
    to find out if two constitutionally equivalent donor atoms differ in
    the configuration of the ligands'''
    m = _SingleBondCopy(mol)
    for atom in m.GetAtoms():
        iso = _GenuineIsotope(atom)
        atom.SetAtomMapNum(0)
        atom.SetIsotope(iso)
    Chem.AssignStereochemistry(m, cleanIt = True, force = True)
    if rdCIPLabeler is not None:
        legacy = {atom.GetIdx(): atom.GetProp('_CIPCode') for atom in m.GetAtoms()
                  if atom.HasProp('_CIPCode')}
        for idx in legacy:
            m.GetAtomWithIdx(idx).ClearProp('_CIPCode')
        try:
            rdCIPLabeler.AssignCIPLabels(m)
        except (ValueError, RuntimeError):
            for idx, label in legacy.items():
                m.GetAtomWithIdx(idx).SetProp('_CIPCode', label)
    # a tag that RDKit keeps for an atom of a ring but that has no CIP
    # label is not a difference in the configuration of the ligands
    for atom in m.GetAtoms():
        if not atom.HasProp('_CIPCode'):
            atom.SetChiralTag(Chem.ChiralType.CHI_UNSPECIFIED)
    plain = list(Chem.CanonicalRankAtoms(m, breakTies = False, includeChirality = False))
    stereo = list(Chem.CanonicalRankAtoms(m, breakTies = False, includeChirality = True))

    return m, plain, stereo


def _Priorities(G, ranks):
    '''Priority numbers of the donor atoms

    Returns:
        Tuple[dict, List[str]]: donor atom => priority number (1 is the
            highest priority), and the reasons why some of the numbers
            are not reliable (empty list if they are)
    '''
    plain, stereo = ranks
    digraph = _Digraph(G)
    reps = {}
    for idx in G.donors:
        reps.setdefault(G.classes[idx], idx)
    nodes = {idx: digraph.Donor(idx) for idx in reps.values()}
    order = sorted(nodes, key = cmp_to_key(lambda i, j: digraph.Compare(nodes[i], nodes[j])),
                   reverse = True)
    problems = []
    number, numbers = 0, {}
    for k, idx in enumerate(order):
        if k and digraph.Compare(nodes[order[k-1]], nodes[idx]) == 0:
            problems.append('donor atoms that differ in constitution are not separated '
                            'by the CIP sequence rules 1 and 2')
        else:
            number += 1
        numbers[G.classes[idx]] = number
    # constitutionally equivalent donor atoms that differ in the stereo descriptors
    for i, j in itertools.combinations(G.donors, 2):
        if G.classes[i] == G.classes[j] and plain[i] == plain[j] and stereo[i] != stereo[j]:
            problems.append('donor atoms differ only in the configuration of the ligands '
                            '(CIP sequence rules 3-5 are not implemented)')
            break

    return {idx: numbers[G.classes[idx]] for idx in G.donors}, problems


#%% Priming convention

def _Automorphisms(G, ligand):
    '''Symmetry operations of the constitution of a ligand

    Returns:
        Tuple[List[dict], bool]: mappings of the atoms of the ligand, and
            the flag showing that all of them were found
    '''
    query = Chem.RWMol()
    local = {}
    for i in ligand:
        atom = Chem.Atom(6)
        atom.SetIsotope(G.classes[i] + 1)
        atom.SetNoImplicit(True)
        local[i] = query.AddAtom(atom)
    for i in ligand:
        for j in G.nbrs[i]:
            if j in local and i < j:
                query.AddBond(local[i], local[j], Chem.BondType.SINGLE)
    query = query.GetMol()
    query.UpdatePropertyCache(strict = False)
    matches = query.GetSubstructMatches(query, uniquify = False, useChirality = False,
                                        maxMatches = _MaxAutomorphisms)
    back = {v: k for k, v in local.items()}
    auts = [{back[k]: back[v] for k, v in enumerate(match)} for match in matches]

    return auts, len(matches) < _MaxAutomorphisms


def _Fragments(G, ligand, donors):
    '''Symmetry-related fragments of a polydentate ligand that contain two
    or more donor atoms each ("a polydentate ligand that contains more than
    one coordinating fragment of a particular kind", IR-9.3.5.3). The ligand
    is cut at the atoms that no symmetry operation moves and at the bonds
    that a symmetry operation turns over; the parts that the symmetry maps
    onto each other are the fragments.

    Returns:
        Tuple[List[List[List[int]]], bool]: groups of equivalent fragments
            (lists of donor atoms), and the flag showing that the symmetry
            of the ligand was examined completely
    '''
    auts, complete = _Automorphisms(G, ligand)
    moving = [s for s in auts if [d for d in donors if s[d] != d]]
    if not moving:
        return [], complete
    fixed = set(i for i in ligand if all(s[i] == i for s in moving))
    cut = set()
    for s in moving:
        for i in ligand:
            j = s[i]
            if j != i and s[j] == i and j in G.nbrs[i]:
                cut.add((min(i, j), max(i, j)))
    # parts of the ligand
    part = {}
    for start in ligand:
        if start in fixed or start in part:
            continue
        part[start] = start
        stack = [start]
        while stack:
            i = stack.pop()
            for j in G.nbrs[i]:
                if j == G.CA or j in fixed or j in part or (min(i, j), max(i, j)) in cut:
                    continue
                part[j] = start
                stack.append(j)
    parts = {}
    for d in donors:
        if d in part:
            parts.setdefault(part[d], []).append(d)
    # orbits of the parts
    groups = []
    seen = set()
    for key in sorted(parts):
        if key in seen:
            continue
        orbit = set(part[s[key]] for s in auts if s[key] in part)
        orbit = sorted(k for k in orbit if k in parts)
        seen.update(orbit)
        if len(orbit) > 1 and len(parts[key]) > 1:
            groups.append([sorted(parts[k]) for k in orbit])

    return groups, complete


def _PrimeGroups(G):
    '''Sets of donor atoms that are told apart by primes (IR-9.3.5.3):
    the donor atoms of each of several identical polydentate ligands, or,
    for a single ligand, of each of its symmetry-related fragments with two
    or more donor atoms. Symmetry-related arms with one donor atom each
    (ethane-1,2-diamine, the ends of a linear tridentate ligand) get no
    primes, as in Example 4 of IR-9.3.4.8 and Example 10 of IR-9.3.5.3.

    Returns:
        Tuple[List[List[List[int]]], bool]: groups of units (lists of donor
            atoms), and the flag showing that the search was complete
    '''
    donors = [[i for i in ligand if i in G.nbrs[G.CA]] for ligand in G.ligands]
    kinds = {}
    for k, ligand in enumerate(G.ligands):
        if len(donors[k]) > 1:
            key = tuple(sorted(G.classes[i] for i in ligand))
            kinds.setdefault(key, []).append(k)
    groups, complete = [], True
    for key in sorted(kinds):
        ks = kinds[key]
        if len(ks) > 1:
            groups.append([donors[k] for k in ks])
        elif len(donors[ks[0]]) > 3:
            found, flag = _Fragments(G, G.ligands[ks[0]], donors[ks[0]])
            groups += found
            complete = complete and flag

    return groups, complete


#%% Configuration index and chirality symbol

def _TransMap(vecs):
    '''Donor atom => donor atom in the trans position (None if there is no)'''
    unit = {k: np.array(v, dtype = float)/np.linalg.norm(v) for k, v in vecs.items()}
    limit = np.cos(np.radians(_TransAngle))
    trans = {}
    for i in unit:
        best = min((float(np.dot(unit[i], unit[j])), j) for j in unit if j != i)
        trans[i] = best[1] if best[0] < limit else None
    for i, j in trans.items():
        if j is not None and trans[j] != i:
            raise _Unassigned('the positions of the donor atoms do not fit the polyhedron')

    return trans


def _Angles(vecs):
    '''Angles (degrees) between the bonds to the donor atoms'''
    unit = {k: np.array(v, dtype = float)/np.linalg.norm(v) for k, v in vecs.items()}
    keys = sorted(unit)

    return {(i, j): float(np.degrees(np.arccos(np.clip(np.dot(unit[i], unit[j]), -1.0, 1.0))))
            for n, i in enumerate(keys) for j in keys[n+1:]}


def _TransMapT4(vecs):
    '''Tetrahedron: no bond angle is close to 180 degrees'''
    if max(_Angles(vecs).values()) > _AxisAngle:
        raise _Unassigned('the positions of the donor atoms do not fit the polyhedron')

    return {i: None for i in vecs}


def _TransMapTBPY5(vecs):
    '''Trigonal bipyramid: the two donor atoms with the largest bond angle
    are axial. The angles in the plane are 120 degrees in the ideal
    polyhedron and are often wider next to a chelate ring, so the common
    limit of _TransMap is not used; a second wide angle between two other
    atoms means a square pyramid.'''
    angles = _Angles(vecs)
    (a, b), widest = max(angles.items(), key = lambda x: x[1])
    rest = max(v for (i, j), v in angles.items() if not {i, j} & {a, b})
    if widest < _AxisAngle or rest > _AxisAngle:
        raise _Unassigned('the positions of the donor atoms do not fit the polyhedron')
    trans = {i: None for i in vecs}
    trans[a], trans[b] = b, a

    return trans


def _TransMapSPY5(vecs):
    '''Square pyramid: the apical donor atom is the one whose widest bond
    angle is the smallest; the four others form two trans pairs'''
    angles = _Angles(vecs)
    angle = lambda i, j: angles[(i, j)] if (i, j) in angles else angles[(j, i)]
    apex = min(vecs, key = lambda i: max(angle(i, j) for j in vecs if j != i))
    base = sorted(i for i in vecs if i != apex)
    first = base[0]
    best = max(base[1:], key = lambda j: angle(first, j) + angle(*[k for k in base[1:] if k != j]))
    other = [k for k in base[1:] if k != best]
    if min(angle(first, best), angle(*other)) < _TransAngle or \
       max(angle(apex, j) for j in base) > _TransAngle:
        raise _Unassigned('the positions of the donor atoms do not fit the polyhedron')

    return {apex: None, first: best, best: first, other[0]: other[1], other[1]: other[0]}


def _IndexSP4(vals, vecs):
    '''Configuration index of a square-planar centre (IR-9.3.3.3): the
    priority number of the donor atom trans to the donor atom of priority 1;
    of two possible values the larger one is taken.

    Arguments:
        vals (dict): donor atom => (priority number, number of primes);
        vecs (dict): donor atom => vector from the central atom

    Returns:
        Tuple[tuple, None, None]: index, and the placeholders for the data
            of the chirality symbol
    '''
    trans = _TransMap(vecs)
    if None in trans.values():
        raise _Unassigned('the positions of the donor atoms do not fit the polyhedron')
    best = min(vals.values())

    return (max(vals[trans[i]] for i in vals if vals[i] == best),), None, None


def _IndexOC6(vals, vecs):
    '''Configuration index of an octahedral centre (IR-9.3.3.4) and the
    data for its chirality symbol (IR-9.3.4.8).

    First digit: the priority number of the donor atom trans to the donor
    atom of priority 1; if there are several, the largest number is taken;
    this pair is the reference axis. Second digit: the priority number of
    the atom trans to the atom of the highest priority in the plane
    perpendicular to the axis, the largest if there is a choice.

    Chirality symbol: the plane is viewed from the atom of priority 1 on the
    reference axis; starting from the atom of the highest priority in the
    plane, the clockwise and the anticlockwise sequences of the priority
    numbers are compared, and the one that is lower at the first point of
    difference gives the symbol, C (clockwise) or A (anticlockwise). If
    several atoms in the plane have the highest priority, the lowest
    sequence of all is taken, whichever of them it starts from (Example 5
    of IR-9.3.4.8: OC-6-24-A); the same is done for several reference axes.

    Returns:
        Tuple[tuple, tuple, set]: index, the lowest sequence, and the
            symbols ("C", "A") of the directions that give it
    '''
    trans = _TransMap(vecs)
    if None in trans.values():
        raise _Unassigned('the positions of the donor atoms do not fit the polyhedron')
    best = min(vals.values())
    axes = [i for i in vals if vals[i] == best]
    d1 = max(vals[trans[i]] for i in axes)
    starts = []
    for a in axes:
        if vals[trans[a]] != d1:
            continue
        plane = [i for i in vals if i not in (a, trans[a])]
        top = min(vals[i] for i in plane)
        starts += [(a, s) for s in plane if vals[s] == top]
    d2 = max(vals[trans[s]] for a, s in starts)
    seqs = []
    for a, s in starts:
        side = [i for i in vals if i not in (a, trans[a], s, trans[s])]
        # seen from the atom a, the turn from s to q is anticlockwise
        # if the vectors s, q, a form a right-handed set
        q = side[0] if np.dot(np.cross(vecs[s], vecs[side[0]]), vecs[a]) > 0 else side[1]
        seqs.append(( (vals[s], vals[trans[q]], vals[trans[s]], vals[q]), 'C' ))
        seqs.append(( (vals[s], vals[q], vals[trans[s]], vals[trans[q]]), 'A' ))
    low = min(seq for seq, sym in seqs)

    return (d1, d2), low, set(sym for seq, sym in seqs if seq == low)


def _IndexT4(vals, vecs):
    '''Chirality symbol of a tetrahedral centre (IR-9.3.4.2); it has no
    configuration index. The centre is viewed with the donor atom of the
    lowest priority pointing away: R if the other three follow clockwise
    from the highest priority to the lowest, S if anticlockwise. With two
    donor atoms of equal priority there is no symbol.

    Returns:
        Tuple[tuple, tuple, set]: empty index, empty sequence, symbols
    '''
    _TransMapT4(vecs)
    order = sorted(vals, key = lambda i: vals[i])
    if len(set(vals.values())) < 4:
        return (), (), set()
    p, q, r, d = order
    # seen from the side opposite to d, the turn from p to q is
    # anticlockwise if the vectors p, q, -d form a right-handed set
    turn = np.dot(np.cross(vecs[p], vecs[q]), -vecs[d])

    return (), (), {'S' if turn > 0 else 'R'}


def _IndexTBPY5(vals, vecs):
    '''Configuration index of a trigonal-bipyramidal centre (IR-9.3.3.6):
    the priority numbers of the two donor atoms on the axis, the lower
    first; and its chirality symbol (IR-9.3.4.5): the plane is viewed from
    the axial atom of the higher priority, C if the three atoms of the
    plane follow clockwise from the highest priority to the lowest, A if
    anticlockwise. No symbol if the axial atoms, or two atoms of the plane,
    have the same priority.

    Returns:
        Tuple[tuple, tuple, set]: index, empty sequence, symbols
    '''
    trans = _TransMapTBPY5(vecs)
    a, b = sorted([i for i, j in trans.items() if j is not None], key = lambda i: vals[i])
    axis = (a, b)
    index = (vals[a], vals[b])
    plane = sorted([i for i in vals if i not in axis], key = lambda i: vals[i])
    if vals[a] == vals[b] or len(set(vals[i] for i in plane)) < 3:
        return index, (), set()
    p, q, r = plane
    turn = np.dot(np.cross(vecs[p], vecs[q]), vecs[a])

    return index, (), {'A' if turn > 0 else 'C'}


def _IndexSPY5(vals, vecs):
    '''Configuration index of a square-pyramidal centre (IR-9.3.3.5):
    the priority number of the apical donor atom, then the priority number
    of the atom trans to the atom of the highest priority in the base (the
    largest if there is a choice); and the data for its chirality symbol
    (IR-9.3.4.6): the base is viewed from the apical atom and treated as
    the plane of an octahedron (see _IndexOC6).

    Returns:
        Tuple[tuple, tuple, set]: index, the lowest sequence, and the
            symbols ("C", "A") of the directions that give it
    '''
    trans = _TransMapSPY5(vecs)
    a = [i for i, j in trans.items() if j is None][0]
    plane = [i for i in vals if i != a]
    top = min(vals[i] for i in plane)
    starts = [s for s in plane if vals[s] == top]
    d2 = max(vals[trans[s]] for s in starts)
    seqs = []
    for s in starts:
        side = [i for i in plane if i not in (s, trans[s])]
        q = side[0] if np.dot(np.cross(vecs[s], vecs[side[0]]), vecs[a]) > 0 else side[1]
        seqs.append(( (vals[s], vals[trans[q]], vals[trans[s]], vals[q]), 'C' ))
        seqs.append(( (vals[s], vals[q], vals[trans[s]], vals[trans[q]]), 'A' ))
    low = min(seq for seq, sym in seqs)

    return (vals[a], d2), low, set(sym for seq, sym in seqs if seq == low)


_Indexes = {'SP': _IndexSP4, 'OH': _IndexOC6, 'TET': _IndexT4,
            'TBP': _IndexTBPY5, 'SPY': _IndexSPY5}


def _Configuration(geom, numbers, groups, vecs):
    '''Configuration index and chirality symbol with the priming convention

    Which of the identical ligands (or fragments) bears the primes is
    arbitrary (IR-9.3.5.3). All choices are examined; the one that gives the
    largest index is taken (convention of EPiC-MACE, in line with the rule
    of the largest number of IR-9.3.3.4), then the one with the lowest
    sequence for the chirality symbol.

    Arguments:
        geom (str): geometry of the complex, a key of _Indexes;
        numbers (dict): donor atom => priority number;
        groups (List[List[List[int]]]): see :func:`_PrimeGroups`;
        vecs (dict): donor atom => vector from the central atom

    Returns:
        Tuple[dict, tuple, Optional[str], bool]: donor atom => (priority
            number, number of primes), the index, the chirality symbol, and
            the flag showing that the choice of the primed ligand changes
            the index
    '''
    func = _Indexes[geom]
    results = []
    for perms in itertools.product(*[itertools.permutations(range(len(g))) for g in groups]):
        vals = {i: (n, 0) for i, n in numbers.items()}
        for group, perm in zip(groups, perms):
            for unit, primes in zip(group, perm):
                for i in unit:
                    vals[i] = (numbers[i], primes)
        index, low, syms = func(vals, vecs)
        results.append((index, low, syms, vals))
    top = max(r[0] for r in results)
    depends = len(set(r[0] for r in results)) > 1
    results = [r for r in results if r[0] == top]
    symbol = None
    if results[0][1] is not None:
        low = min(r[1] for r in results)
        results = [r for r in results if r[1] == low]
        syms = set.union(*[r[2] for r in results])
        symbol = syms.pop() if len(syms) == 1 else None

    return results[0][3], top, symbol, depends


def _FormatNumber(val):
    return str(val[0]) + "'"*val[1]


#%% Skew-line convention

def _SkewLine(G, vecs):
    '''Skew-line symbol of a tris(bidentate) or cis-bis(bidentate)
    octahedral complex (IR-9.3.4.11 - IR-9.3.4.13): each chelate ring is the
    line through its two donor atoms; two skew lines define a helix, a
    right-handed helix is "Delta", a left-handed one is "Lambda".

    Returns:
        Optional[str]: "Delta", "Lambda", or None for other complexes
    '''
    donors = [[i for i in ligand if i in vecs] for ligand in G.ligands]
    chelates = [d for d in donors if len(d) == 2]
    others = [d for d in donors if len(d) != 2]
    if len(vecs) != 6 or len(chelates) not in (2, 3) or [d for d in others if len(d) != 1]:
        return None
    trans = _TransMap(vecs)
    if [d for d in chelates if trans[d[0]] == d[1]]:
        return None
    if len(others) == 2 and trans[others[0][0]] == others[1][0]:
        return None # trans-bis(bidentate): the lines are parallel
    signs = set()
    for (a1, a2), (b1, b2) in itertools.combinations(chelates, 2):
        a = np.array(vecs[a2]) - np.array(vecs[a1])
        b = np.array(vecs[b2]) - np.array(vecs[b1])
        n = (np.array(vecs[b1]) + np.array(vecs[b2]) - np.array(vecs[a1]) - np.array(vecs[a2]))/2
        norm = np.linalg.norm(a)*np.linalg.norm(b)*np.linalg.norm(n)
        h = float(np.dot(np.cross(a, b), n)*np.dot(a, b))
        # 0.41 for the edges of a regular octahedron
        if not norm or abs(h)/(norm*np.linalg.norm(a)*np.linalg.norm(b)) < 0.1:
            return None # the lines are (nearly) parallel or cross
        signs.add('Delta' if h < 0 else 'Lambda')

    return signs.pop() if len(signs) == 1 else None


#%% Stereodescriptors of the ligands

def _LigandDescriptors(mol, labelled, idx_CA):
    '''CIP labels of the stereocentres and of the double bonds of the
    coordinated ligands. They are assigned by RDKit to the complex without
    donor labels, with the bonds to the central atom taken as ordinary
    bonds, so that the central atom is a substituent of a donor atom.

    Arguments:
        mol (Type[Chem.Mol]): complex (Complex.mol);
        labelled (Type[Chem.Mol]): the label-free copy made by _StereoRanks;
        idx_CA (int): index of the central atom

    Returns:
        Tuple[List[dict], List[int]]: descriptors ("atoms": indexes of the
            atom or of the two atoms of the double bond, "label"), and the
            indexes of the atoms whose configuration is defined in the
            complex but has no CIP label
    '''
    done = rdCIPLabeler is not None
    out = []
    found = set()
    for atom in labelled.GetAtoms():
        if atom.GetIdx() != idx_CA and atom.HasProp('_CIPCode'):
            out.append({'atoms': [atom.GetIdx()], 'label': atom.GetProp('_CIPCode')})
            found.add(atom.GetIdx())
    for bond in labelled.GetBonds():
        label = None
        if done and bond.HasProp('_CIPCode'):
            label = bond.GetProp('_CIPCode')
        elif not done:
            label = {Chem.BondStereo.STEREOE: 'E', Chem.BondStereo.STEREOZ: 'Z'}.get(bond.GetStereo())
        if label:
            out.append({'atoms': [bond.GetBeginAtomIdx(), bond.GetEndAtomIdx()], 'label': label})
    tags = (Chem.ChiralType.CHI_TETRAHEDRAL_CW, Chem.ChiralType.CHI_TETRAHEDRAL_CCW)
    rest = [a.GetIdx() for a in mol.GetAtoms()
            if a.GetChiralTag() in tags and a.GetIdx() not in found and a.GetIdx() != idx_CA]

    return out, rest


def _PlanarDescriptors(mol, idx_CA, ligands, rest):
    '''Descriptors of the planar-chiral rings of metallocene units (ferrocenyl
    ligands), "Rp" or "Sp", by the rule of Schloegl that is common for
    ferrocenes: the ring is viewed from the side opposite to the metal; Rp if
    the shorter way around the ring from the substituent of the highest priority
    to the next one is clockwise, Sp if it is anticlockwise. The priorities are
    those of the CIP sequence rules 1 and 2. The descriptor is given to the ring
    atom that bears the substituent of the highest priority; it replaces the
    R and S that RDKit gives to single ring atoms.
    
    Arguments:
        mol (Type[Chem.Mol]): complex (Complex.mol);
        idx_CA (int): index of the central atom;
        ligands, rest: result of :func:`_LigandDescriptors`
    
    Returns:
        Tuple[List[dict], List[int]]: new values of ligands and rest
    '''
    units = _FindUnits(mol)
    if not units:
        return ligands, rest
    ring_atoms = {i for unit in units for ring in unit.rings for i in ring}
    ligands = [item for item in ligands if not set(item['atoms']) & ring_atoms]
    rest = [i for i in rest if i not in ring_atoms]
    digraph = None
    keep = [] # _Digraph.Compare identifies nodes by id(): they must stay alive
    for unit in units:
        for ring in unit.rings:
            face = _GetFace(mol, unit, ring)
            if face is None:
                continue
            subs = _Substituted(mol, unit, ring)
            try:
                if digraph is None:
                    digraph = _Digraph(_Graph(mol, idx_CA))
                G = digraph.G
                nodes = {}
                keep.append(nodes)
                for i in subs:
                    j = _Outer(mol, unit, ring, i)
                    nodes[i] = digraph._New(j, G.Z[j], G.mass[j], i, frozenset((i, j)))
                order = sorted(subs, key = cmp_to_key(lambda i, j: digraph.Compare(nodes[i], nodes[j])),
                               reverse = True)
                tie = any(digraph.Compare(nodes[i], nodes[j]) == 0 for i, j in zip(order[:2], order[1:3]))
            except _Unassigned:
                tie = True
            if tie:
                rest += subs
                continue
            n = len(ring)
            # steps from the first to the second one along the list; the list
            # is clockwise seen from the metal if the face is +1
            step = (ring.index(order[1]) - ring.index(order[0])) % n
            if 2*step == n:
                rest += subs
                continue
            clockwise = (step < n - step) == (face == -1)
            ligands.append({'atoms': [order[0]], 'label': 'Rp' if clockwise else 'Sp'})
    
    return ligands, rest


#%% Main functions

def _Prepare(X):
    '''The part of the assignment that does not depend on the positions
    of the donor atoms: descriptors of the ligands, priority numbers, and
    the sets of donor atoms for the priming convention

    Returns:
        dict: "symbol", "reason" (why the descriptor of the centre cannot
            be assigned, or None), "unresolved" (True if the reason is in
            the priority numbers), "ligands", "unlabelled", and, if
            available, "graph", "numbers", "groups", "complete"
    '''
    P = {'symbol': None, 'reason': None, 'unresolved': False,
         'ligands': None, 'unlabelled': None}
    mol = X.mol
    # ligand descriptors do not depend on the polyhedron
    try:
        labelled, plain, stereo = _StereoRanks(mol)
        P['ligands'], P['unlabelled'] = _PlanarDescriptors(
            mol, X._idx_CA, *_LigandDescriptors(mol, labelled, X._idx_CA))
    except (ValueError, RuntimeError) as e:
        P['reason'] = f'stereochemistry of the ligands was not perceived: {e}'
        return P
    if X.geom not in _Polyhedra:
        P['reason'] = f'descriptors of the geometry {X.geom} are not implemented'
        return P
    symbol, CN = _Polyhedra[X.geom]
    donors = sorted(X._DAs)
    if [i for i in donors if mol.GetAtomWithIdx(i).GetAtomicNum() == 0]:
        P['reason'] = 'haptic ligands are not supported'
        return P
    if len(donors) != CN:
        P['reason'] = f'{symbol} needs {CN} donor atoms, the complex has {len(donors)}'
        return P
    P['symbol'] = symbol
    try:
        G = _Graph(mol, X._idx_CA)
        P['graph'] = G
        P['numbers'], problems = _Priorities(G, (plain, stereo))
        if problems:
            P['unresolved'] = True
            raise _Unassigned('; '.join(sorted(set(problems))))
        P['groups'], P['complete'] = _PrimeGroups(G)
    except _Unassigned as e:
        P['reason'] = str(e)

    return P


def _Describe(X, coords = None, P = None):
    '''Assigns the descriptors to a complex

    Arguments:
        X (Type[Complex]): complex;
        coords (Optional[dict]): atom index => coordinates, to use the
            actual positions of the central and the donor atoms instead of
            the vertices of the ideal polyhedron;
        P (Optional[dict]): result of :func:`_Prepare` for this complex

    Returns:
        dict: see Complex.GetIUPACDescriptor; atoms are given by their
            indexes in Complex.mol
    '''
    if P is None:
        P = _Prepare(X)
    out = {'polyhedral_symbol': P['symbol'], 'configuration_index': None,
           'chirality_symbol': None, 'descriptor': None, 'skew_line': None,
           'priorities': None, 'primes_by_convention': None,
           'ligands': P['ligands'], 'unlabelled': P['unlabelled'],
           'status': 'unsupported', 'reason': P['reason'], 'reference': Reference}
    if P['symbol'] is None:
        return out
    out['status'] = 'unresolved'
    if 'numbers' in P:
        out['priorities'] = {i: str(n) for i, n in P['numbers'].items()}
    if P['reason']:
        return out
    try:
        donors = sorted(X._DAs)
        if coords is not None:
            origin = np.array(coords[X._idx_CA], dtype = float)
            vecs = {i: np.array(coords[i], dtype = float) - origin for i in donors}
        else:
            if X.err_init:
                raise _Unassigned('the positions of the donor atoms are not defined')
            geom = X._Geoms[X.geom]
            origin = np.array(list(geom['CA']))
            vecs = {i: np.array(list(geom[num])) - origin for i, num in X._DAs.items()}
        vals, index, chirality, depends = _Configuration(X.geom, P['numbers'], P['groups'], vecs)
        out['priorities'] = {i: _FormatNumber(v) for i, v in vals.items()}
        out['configuration_index'] = ''.join(_FormatNumber(v) for v in index) or None
        out['chirality_symbol'] = chirality
        out['primes_by_convention'] = depends
        out['descriptor'] = '-'.join(x for x in (P['symbol'], out['configuration_index'], chirality) if x)
        if X.geom == 'OH':
            out['skew_line'] = _SkewLine(P['graph'], vecs)
        out['status'] = 'assigned'
        if not P['complete']:
            out['status'] = 'incomplete'
            out['reason'] = 'the symmetry of a ligand was not examined completely, ' \
                            'the primes may be misplaced'
        elif P['unlabelled']:
            out['status'] = 'incomplete'
            out['reason'] = 'the configuration of some atoms of the ligands is defined ' \
                            'only relative to the coordination polyhedron and is not ' \
                            'expressed by the descriptors'
        elif not chirality and not out['skew_line'] and not P['ligands'] \
             and coords is None and X.IsEnantiomeric():
            out['status'] = 'incomplete'
            out['reason'] = 'the stereomer is chiral, but the arrangement of the priority ' \
                            'numbers is not (the chirality comes from the way the donor ' \
                            'atoms are linked): its mirror image has the same descriptor'
    except _Unassigned as e:
        out['reason'] = str(e)

    return out
