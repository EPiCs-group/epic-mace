'''Superposition and comparison of 3D structures: conformers and stereomers
of one complex, or members of a family with different substituents.

Atoms are paired by the bonds, not by their numbers alone: a phenyl ring
turned by 180 degrees, permuted methyl groups or two exchanged equal ligands
give the same structure, and a pairing by numbers would report a large RMSD.
All assignments of the donor atoms allowed by the symmetry of the molecular
graph are tried, and for each of them the symmetric branches (phenyl, CF3,
tBu, PPh3, ...) are matched to the other structure one by one until nothing
improves. This finds the best pairing in all tested cases, but it is not a
proof: the RMSD is an upper bound.

The compared atoms are the "skeleton": all atoms but hydrogens, and the
hydrogens bound to the metal. The centroids of haptic ligands stand for their
donor in the coordination sphere.
'''

#%% Imports

from copy import deepcopy
from itertools import permutations

import numpy as np
from rdkit import Chem

from . import _shape


#%% Constants

MaxPermutations = 720       # of the donor atoms
MaxBranchMatches = 200      # automorphisms of one branch
MaxCycles = 20              # of the refinement
MaxStarts = 3               # pairings and branches for additional starts
MaxStartImages = 24         # symmetries of a branch for them
MatchDistance = 0.5         # A, between atoms of a matching part
MinHeight = 0.2             # A, of a triangle of atoms that defines an orientation
SameFit = 0.1               # A, between fits of three atoms that count as equally good


#%% Structures

class Skeleton:
    '''Atoms that are compared, and their graph; see :class:`Structure` for
    the attributes. This class has the atoms in the order of X.mol3D and no
    data that are not needed for a superposition.

    Arguments:
        X (mace.Complex): complex with conformers
        confId (int): conformer
        polar (bool): use all hydrogens that are not bound to carbon
    '''

    n_core = 0

    def __init__(self, X, confId = 0, polar = False):
        self.symbols = ['X' if atom.GetAtomicNum() == 0 else atom.GetSymbol()
                        for atom in X.mol3D.GetAtoms()]
        self.coords = X.mol3D.GetConformer(confId).GetPositions()
        self.metal = X._idx_CA
        self.donors = sorted(X._DAs)
        self.haptic = {c: list(atoms) for c, atoms in X._haptic_DAs.items() if atoms}
        self.bonds = [tuple(sorted((b.GetBeginAtomIdx(), b.GetEndAtomIdx())))
                      for b in X.mol3D.GetBonds()]
        self._SetGraph(polar)

    def _SetGraph(self, polar = False):
        '''Compared atoms and their graph; a centroid is bound to all atoms of
        its ligand, so that rotations of the ring are symmetries'''
        bound = [set() for _ in self.symbols]
        edges = set(self.bonds)
        for c, atoms in self.haptic.items():
            edges |= {tuple(sorted((c, i))) for i in atoms}
        for i, j in edges:
            bound[i].add(j)
            bound[j].add(i)
        self.nodes = [i for i, s in enumerate(self.symbols)
                      if s != 'H' or self.metal in bound[i] or i in self.donors or
                      (polar and all(self.symbols[j] != 'C' for j in bound[i]))]
        keep = set(self.nodes)
        self.edges = {(i, j) for i, j in edges if i in keep and j in keep}

    @property
    def sphere(self):
        '''The metal and the donors'''
        return [self.metal] + self.donors


class Structure(Skeleton):
    '''Atoms, bonds and donors of a conformer in the output order of MACE

    Attributes:
        symbols (List[str]): elements; "X" for the centroid of a haptic ligand
        coords (np.ndarray): N x 3, A
        bonds (List[Tuple[int, int]]): bonds, those of the metal included
        metal (int): index of the central atom
        donors (List[int]): donor atoms; the centroid for a haptic ligand
        haptic (Dict[int, List[int]]): centroid => its coordinated atoms
        n_core (int): number of the atoms of the core, which have the same
            numbers in all members of a family; 0 if not known
        geom (str): coordination geometry of MACE
    '''

    def __init__(self, X, confId = 0):
        self.symbols, coords = X.GetOutputAtoms(confId)
        self.coords = np.array(coords, dtype = float)
        N = X.mol3D.GetNumAtoms()
        number = {idx: n for n, idx in enumerate(X._GetExportOrder()[:N])}
        self.metal = number[X._idx_CA]
        self.donors = sorted(number[idx] for idx in X._DAs)
        self.haptic = {number[c]: [number[i] for i in atoms]
                       for c, atoms in X._haptic_DAs.items() if atoms}
        bonds = {tuple(sorted((number[b.GetBeginAtomIdx()], number[b.GetEndAtomIdx()])))
                 for b in X.mol3D.GetBonds()}
        # hydrogens of Cp and arene rings that are added on export
        for k, add in enumerate(X._GetOutputRingHydrogens(confId)):
            bonds.add((number[add['anchor_idx']], N + k))
        self.bonds = sorted(bonds)
        self.n_core = X.GetNumbering().get('n_core') or 0
        self.geom = X.geom
        self.shape = _shape.ConformerShape(X, confId)
        self._SetGraph()

    def Label(self, idx):
        '''Name of an atom with its number in the xyz-file (from 1)'''
        if idx in self.haptic:
            atoms = self.haptic[idx]
            elements = ''.join(sorted({self.symbols[i] for i in atoms}))
            return f'\u03b7{len(atoms)}-{elements}{min(atoms) + 1}'
        return f'{self.symbols[idx]}{idx + 1}'


#%% Pairs of atoms

def _Graph(S, nodes, colors):
    '''Graph as an RDKit molecule: elements, but no charges, bond orders and
    stereochemistry; colors are extra labels of atoms (dict idx => int > 0)'''
    mol = Chem.RWMol()
    table = Chem.GetPeriodicTable()
    pos = {}
    for i in nodes:
        # all metals are equal, to compare a series of metals
        atom = Chem.Atom(0 if i == S.metal or S.symbols[i] == 'X'
                         else table.GetAtomicNumber(S.symbols[i]))
        atom.SetNoImplicit(True)
        atom.SetIsotope(1000 if i == S.metal else colors.get(i, 0))
        pos[i] = mol.AddAtom(atom)
    for i, j in S.edges:
        if i in pos and j in pos:
            mol.AddBond(pos[i], pos[j], Chem.BondType.SINGLE)
    mol = mol.GetMol()
    mol.UpdatePropertyCache(strict = False)
    Chem.FastFindRings(mol)
    return mol


def _Match(A, nodes_A, colors_A, B, nodes_B, colors_B, limit = 1):
    '''Isomorphisms of two graphs as dictionaries atom of A => atom of B'''
    if len(nodes_A) != len(nodes_B):
        return []
    a, b = _Graph(A, nodes_A, colors_A), _Graph(B, nodes_B, colors_B)
    if a.GetNumBonds() != b.GetNumBonds():
        return []
    found = b.GetSubstructMatches(a, uniquify = False, maxMatches = limit)
    # a query atom of zero atomic number would match everything
    out = []
    for match in found:
        pairs = {nodes_A[k]: nodes_B[m] for k, m in enumerate(match)}
        if all((i == A.metal) == (j == B.metal) and
               (i == A.metal or A.symbols[i] == B.symbols[j]) and
               colors_A.get(i, 0) == colors_B.get(j, 0) for i, j in pairs.items()):
            out.append(pairs)
    return out


def _DonorPairings(A, B):
    '''One-to-one assignments of the donors of A to those of B that keep the
    elements (and the hapticity)'''
    kind = lambda S, d: (S.symbols[d], len(S.haptic.get(d, ())))
    if sorted(kind(A, d) for d in A.donors) != sorted(kind(B, d) for d in B.donors):
        return
    n = 0
    for perm in permutations(B.donors):
        if all(kind(A, a) == kind(B, b) for a, b in zip(A.donors, perm)):
            n += 1
            if n > MaxPermutations:
                return
            yield dict(zip(A.donors, perm))


def _CommonCore(A, B):
    '''Atoms with the same number, element and bonds in two members of a
    family that are connected with the metal'''
    n = min(A.n_core, B.n_core)
    keep = {i for i in set(A.nodes) & set(B.nodes)
            if i < n and (i == A.metal or A.symbols[i] == B.symbols[i])}
    core, stack = {A.metal}, [A.metal]
    edges = A.edges & B.edges
    while stack:
        i = stack.pop()
        for edge in edges:
            if i in edge:
                j = edge[0] + edge[1] - i
                if j in keep and j not in core:
                    core.add(j)
                    stack.append(j)
    return sorted(core)


def _Pairings(A, B):
    '''Pairs of atoms of two structures

    Returns:
        Tuple[str, List[dict]]: what is paired ("molecule", "core": the
        common core of two members of a family, or "sphere": the metal and
        the donors only) and one pairing for each allowed assignment of the
        donors
    '''
    donors = list(_DonorPairings(A, B))
    candidates = [('molecule', A.nodes, B.nodes)]
    if A.metal == B.metal:
        core = _CommonCore(A, B)
        if len(core) > len(A.sphere) and set(A.sphere) | set(B.sphere) <= set(core):
            candidates.append(('core', core, core))
    for what, nodes_A, nodes_B in candidates:
        found = []
        for pairs in donors:
            color_A = {a: k + 1 for k, a in enumerate(pairs)}
            color_B = {b: k + 1 for k, b in enumerate(pairs.values())}
            found += _Match(A, nodes_A, color_A, B, nodes_B, color_B)
        if found:
            return what, found
    return 'sphere', [{**pairs, A.metal: B.metal} for pairs in donors]


def _Branches(S, nodes):
    '''Parts of the molecule that hang on one atom, seen from the metal: this
    atom and everything that is cut off from the metal without it. All
    substituents of the atom belong to one branch, so equal ones can be
    exchanged.

    Returns:
        List[Tuple[int, List[int]]]: (atom, the branch with it), the larger
        ones first
    '''
    keep = set(nodes)
    near = {i: set() for i in nodes}
    for i, j in S.edges:
        if i in keep and j in keep:
            near[i].add(j)
            near[j].add(i)
    out = []
    for root in nodes:
        if root == S.metal:
            continue
        # everything that is reached from the metal without the root
        seen, stack = {S.metal}, [S.metal]
        while stack:
            for j in near[stack.pop()]:
                if j not in seen and j != root:
                    seen.add(j)
                    stack.append(j)
        cut = keep - seen
        if len(cut) > 2:
            out.append((root, sorted(cut)))
    return sorted(out, key = lambda item: -len(item[1]))


#%% Superposition

def _Fit(P, Q, mirror = False):
    '''Rotation R and translation t with R @ p + t ~ q (least squares); R
    has a reflection if mirror is set'''
    p0, q0 = P.mean(axis = 0), Q.mean(axis = 0)
    U, S, Vt = np.linalg.svd((P - p0).T @ (Q - q0))
    sign = np.sign(np.linalg.det(Vt.T @ U.T)) * (-1 if mirror else 1)
    R = Vt.T @ np.diag([1.0, 1.0, sign]) @ U.T
    return R, q0 - R @ p0


def _LowestRMS(P, Qs, mirror = False):
    '''RMSD of P and each of the arrays Qs after superposition'''
    P, Qs = P - P.mean(axis = 0), Qs - Qs.mean(axis = 1, keepdims = True)
    M = np.einsum('ni,knj->kij', P, Qs)
    S = np.linalg.svd(M, compute_uv = False)
    S[:, 2] *= np.sign(np.linalg.det(M)) * (-1 if mirror else 1)
    d2 = ((P**2).sum() + (Qs**2).sum(axis = (1, 2)) - 2 * S.sum(axis = 1)) / len(P)
    return np.sqrt(np.maximum(d2, 0))


def _RMS(P, Q):
    return float(np.sqrt(((P - Q)**2).sum(axis = 1).mean()))


class Superposition:
    '''Result of :func:`Superpose`

    Attributes:
        R, t: the coordinates of B in the frame of A are ``B @ R.T + t``
        pairs (Dict[int, int]): atoms of A => atoms of B
        what (str): paired atoms: "molecule", "core" or "sphere"
        mirrored (bool): B was reflected
        matched (List[int]): atoms of A closer than MatchDistance to their
            partners
        rmsd (float): of all paired atoms except centroids, A
        rmsd_sphere (float): of the metal and the donors, A
        largest (Tuple[int, float]): atom of A that is farthest from its
            partner, and the distance
    '''

    def __init__(self, A, B, pairs, what, R, t, mirrored):
        self.R, self.t, self.pairs, self.what, self.mirrored = R, t, pairs, what, mirrored
        moved = B.coords @ R.T + t
        real = [(i, j) for i, j in pairs.items() if A.symbols[i] != 'X']
        I, J = map(list, zip(*real))
        d = np.linalg.norm(A.coords[I] - moved[J], axis = 1)
        self.rmsd = float(np.sqrt((d**2).mean()))
        self.matched = [i for i, dist in zip(I, d) if dist < MatchDistance]
        S = A.sphere
        self.rmsd_sphere = _RMS(A.coords[S], moved[[pairs[i] for i in S]])
        self.largest = (I[int(d.argmax())], float(d.max()))


def _Refine(A, B, pairs, branches, fit_on, mirror, start_on):
    '''Improves the pairs inside the branches and the superposition in turns

    Arguments:
        pairs (np.ndarray): partner in B of each atom of A, or -1
        branches (List[Tuple[np.ndarray, np.ndarray]]): atoms of A, and their
            images for each symmetry of the branch
        fit_on, start_on (List[int]): atoms of A for the superposition, and
            for the first one
    '''
    pairs = pairs.copy()
    R, t = _Fit(B.coords[pairs[start_on]], A.coords[start_on], mirror)
    for _ in range(MaxCycles):
        moved = B.coords @ R.T + t
        changed = False
        for atoms, images in branches:
            costs = ((A.coords[atoms] - moved[pairs[images]])**2).sum(axis = (1, 2))
            k = int(costs.argmin())
            if costs[k] < ((A.coords[atoms] - moved[pairs[atoms]])**2).sum() - 1e-9:
                pairs[atoms] = pairs[images[k]]
                changed = True
        R, t = _Fit(B.coords[pairs[fit_on]], A.coords[fit_on], mirror)
        if not changed:
            break
    return pairs, R, t


def _Ligands(A, nodes):
    '''Ligands with the metal: atoms that are connected without it'''
    left = [i for i in nodes if i != A.metal]
    near = {i: set() for i in left}
    for i, j in A.edges:
        if i in near and j in near:
            near[i].add(j)
            near[j].add(i)
    out, seen = [], set()
    for root in left:
        if root in seen:
            continue
        part, stack = {root}, [root]
        while stack:
            for j in near[stack.pop()] - part:
                part.add(j)
                stack.append(j)
        seen |= part
        out.append(sorted(part | {A.metal}))
    return sorted(out, key = lambda atoms: -len(atoms))


def _RefinePart(A, B, pairs, branches, start_on, mirror):
    '''Like :func:`_Refine`, but the superposition is made on the atoms that
    are close to their partners; the first one is made on start_on'''
    fit_on, best = start_on, None
    for _ in range(MaxCycles):
        new, R, t = _Refine(A, B, pairs, branches, fit_on, mirror, fit_on)
        paired = [i for i in np.flatnonzero(new >= 0) if A.symbols[i] != 'X']
        near = np.linalg.norm(A.coords[paired] - (B.coords @ R.T + t)[new[paired]], axis = 1) \
               < MatchDistance
        fit_on = [i for i, close in zip(paired, near) if close]
        grown = best is None or len(fit_on) > best[0]
        if best is None or len(fit_on) >= best[0]:
            best = (len(fit_on), new, R, t)
        if not grown or len(fit_on) < 3:
            break
        pairs = new
    return best[1:]


class Pairing:
    '''Everything about two structures that depends on their graphs only: it
    is the same for all pairs of conformers of one complex

    Attributes:
        what (str): see :func:`_Pairings`
        nodes (List[int]): paired atoms of A
        arrays (List[np.ndarray]): partner in B of each atom of A, or -1, for
            each assignment of the donors
        branches: see :func:`_Refine`

    Raises:
        ValueError: the donor atoms are different
    '''

    def __init__(self, A, B):
        self.what, pairings = _Pairings(A, B)
        if not pairings:
            raise ValueError('the structures have different donor atoms')
        self.nodes = sorted(pairings[0])
        self.branches = []
        if self.what != 'sphere':
            for root, atoms in _Branches(A, self.nodes):
                found = _Match(A, atoms, {root: 1}, A, atoms, {root: 1}, MaxBranchMatches)
                if len(found) > 1:
                    self.branches.append((np.array(atoms),
                                          np.array([[sym[i] for i in atoms] for sym in found])))
        self.arrays = []
        for pairs in pairings:
            array = np.full(len(A.symbols), -1)
            array[list(pairs)] = list(pairs.values())
            self.arrays.append(array)


def Superpose(A, B, fit = 'molecule', mirror = False, pairing = None, below = None):
    '''Superimposes structure B on structure A

    Arguments:
        A, B (Structure): structures
        fit (str): atoms to superimpose: "molecule" (the whole skeleton, or
            the common core of two members of a family), "sphere" (the metal
            and the donor atoms) or "part" (as many atoms as possible with a
            partner closer than MatchDistance, e.g. the ligand that two
            stereomers have in the same position)
        mirror (bool): try the mirror image of B as well, and take it if it
            fits better
        pairing (Optional[Pairing]): that of A and B, if it is known
        below (Optional[float]): stop as soon as the RMSD of the whole
            molecule is lower than this value, A

    Returns:
        Optional[Superposition]: the best one; None if ``below`` is given and
        it is certain that no superposition reaches it

    Raises:
        ValueError: the donor atoms are different
    '''
    if fit not in ('molecule', 'sphere', 'part'):
        raise ValueError(f'Bad fit: {fit}')
    pairing = pairing or Pairing(A, B)
    what, nodes, branches = pairing.what, pairing.nodes, pairing.branches
    real = [i for i in nodes if A.symbols[i] != 'X']
    fit_on = A.sphere if fit == 'sphere' else real if len(real) > 2 else nodes
    results = []

    def refine(array, reflect, start_on):
        if fit == 'part':
            array, R, t = _RefinePart(A, B, array, branches, start_on, reflect)
        else:
            array, R, t = _Refine(A, B, array, branches, fit_on, reflect, start_on)
        res = Superposition(A, B, {i: int(array[i]) for i in nodes}, what, R, t, reflect)
        key = {'molecule': (res.rmsd,), 'sphere': (res.rmsd_sphere, res.rmsd),
               'part': (-len(res.matched), res.rmsd)}[fit]
        results.append((tuple(round(x, 4) for x in key), len(results), res, array))
        return below is not None and res.rmsd < below

    starts = [(reflect, array) for reflect in ((False, True) if mirror else (False,))
              for array in pairing.arrays]
    if below is not None:
        # the RMSD of a part gives a lower limit for the whole
        sphere = [i for i in A.sphere if A.symbols[i] != 'X']
        images = B.coords[np.array(pairing.arrays)[:, sphere]]
        rms = np.concatenate([_LowestRMS(A.coords[sphere], images, reflect)
                              for reflect in ((False, True) if mirror else (False,))])
        limit = rms * np.sqrt(len(sphere) / len(real))
        starts = [starts[k] for k in np.argsort(rms, kind = 'stable') if limit[k] < below]
        if not starts:
            return None

    for reflect, array in starts:
        if refine(array, reflect, A.sphere):
            return results[-1][2]
        if fit == 'part':
            for ligand in _Ligands(A, nodes):
                if len(ligand) > 3:
                    refine(array, reflect, ligand)
    # the metal and the donors alone can be a poor start (e.g. two donors in
    # line with the metal): start from a symmetric branch as well
    for _, _, res, array in sorted(results, key = lambda item: item[:2])[:MaxStarts]:
        for atoms, images in branches[:MaxStarts]:
            for image in images[:MaxStartImages]:
                turned = array.copy()
                turned[atoms] = array[image]
                if refine(turned, res.mirrored, sorted(set(A.sphere) | set(atoms))):
                    return results[-1][2]

    return min(results, key = lambda item: item[:2])[2]


#%% Superposition on selected atoms

def CheckAtoms(S, atoms):
    '''Checks that three atoms define the orientation of a structure

    Raises:
        ValueError: they do not
    '''
    if len(atoms) != 3 or len(set(atoms)) != 3 or not all(0 <= i < len(S.symbols) for i in atoms):
        raise ValueError('three different atoms are needed')
    p = S.coords[list(atoms)]
    sides = [np.linalg.norm(p[i] - p[j]) for i, j in ((0, 1), (0, 2), (1, 2))]
    if np.linalg.norm(np.cross(p[1] - p[0], p[2] - p[0])) < MinHeight*max(sides):
        raise ValueError('the three atoms are on one line')


def FindAtoms(A, B, atoms, mirror = False):
    '''Partners in structure B of three atoms of structure A. If equivalent
    atoms are possible partners, those are taken that fit the three atoms and,
    if several fit them equally well, the other atoms best.

    Arguments:
        A, B (Structure): structures
        atoms (List[int]): atoms of A
        mirror (bool): B can be reflected

    Returns:
        List[int]: atoms of B

    Raises:
        ValueError: there are no partners
    '''
    pairing = Pairing(A, B)
    atoms = list(atoms)
    if not set(atoms) <= set(pairing.nodes):
        raise ValueError('not all of the three atoms have partners')
    real = [i for i in pairing.nodes if A.symbols[i] != 'X']
    results = []
    for array in pairing.arrays:
        # other partners by the symmetry of the substituents
        starts = {tuple(array[atoms]): array}
        for branch, images in pairing.branches:
            if set(atoms) & set(branch.tolist()):
                for image in images:
                    turned = array.copy()
                    turned[branch] = array[image]
                    starts.setdefault(tuple(turned[atoms]), turned)
        for start in starts.values():
            for reflect in ((False, True) if mirror else (False,)):
                pairs, R, t = _Refine(A, B, start, pairing.branches, atoms, reflect, atoms)
                moved = B.coords @ R.T + t
                results.append((_RMS(A.coords[atoms], moved[pairs[atoms]]),
                                _RMS(A.coords[real], moved[pairs[real]]), pairs[atoms].tolist()))
    limit = min(results)[0] + SameFit
    return min((res for res in results if res[0] <= limit), key = lambda res: res[1])[2]


def SuperposeAtoms(A, B, atoms_A, atoms_B, mirror = False):
    '''Superimposes three atoms of structure B on three atoms of structure A

    Arguments:
        A, B (Structure): structures; their donor atoms can be different
        atoms_A, atoms_B (List[int]): atoms, in the same order
        mirror (bool): take the mirror image of B if its other atoms fit
            better

    Returns:
        Tuple[np.ndarray, np.ndarray, float, Optional[Superposition]]: R and
        t (see :class:`Superposition`), the RMSD of the three atoms, and the
        superposition with the pairs of all atoms; None if the structures
        have different donor atoms
    '''
    CheckAtoms(A, atoms_A)
    CheckAtoms(B, atoms_B)
    P, Q = B.coords[list(atoms_B)], A.coords[list(atoms_A)]
    try:
        pairing = Pairing(A, B)
    except ValueError:
        R, t = _Fit(P, Q)
        return R, t, _RMS(P @ R.T + t, Q), None
    best = None
    for reflect in ((False, True) if mirror else (False,)):
        R, t = _Fit(P, Q, reflect)
        moved = B.coords @ R.T + t
        for array in pairing.arrays:
            pairs = array.copy()
            for atoms, images in pairing.branches:
                costs = ((A.coords[atoms] - moved[pairs[images]])**2).sum(axis = (1, 2))
                pairs[atoms] = pairs[images[int(costs.argmin())]]
            res = Superposition(A, B, {i: int(pairs[i]) for i in pairing.nodes}, pairing.what, R, t, reflect)
            if best is None or res.rmsd < best.rmsd - 1e-6:
                best = res
    return best.R, best.t, _RMS(P @ best.R.T + best.t, Q), best


#%% Conformers of one complex

class ConformerComparison:
    '''RMSD between conformers of one complex, for the search of duplicates

    All atoms but the hydrogens on carbon are compared. Equal atoms can be
    exchanged, and the mirror image is the same conformer if the complex is
    achiral.

    Arguments:
        X (mace.Complex): complex
        mirror (Optional[bool]): accept mirror images; by default, if the
            complex is achiral
    '''

    def __init__(self, X, mirror = None):
        self.X = X
        self.mirror = not X.IsEnantiomeric() if mirror is None else mirror
        self._skeletons, self._pairing = {}, None

    def _Skeleton(self, confId):
        '''Skeleton and the distances of its atoms from their centroid, sorted
        for each element'''
        if confId not in self._skeletons:
            S = Skeleton(self.X, confId, polar = True)
            real = [i for i in S.nodes if S.symbols[i] != 'X']
            r = np.linalg.norm(S.coords[real] - S.coords[real].mean(axis = 0), axis = 1)
            order = sorted(range(len(real)), key = lambda k: (S.symbols[real[k]], r[k]))
            self._skeletons[confId] = (S, r[order])
        return self._skeletons[confId]

    def Forget(self, confId):
        '''To be called if the coordinates of a conformer change'''
        self._skeletons.pop(confId, None)

    def IsClose(self, confId1, confId2, threshold):
        '''Checks if the RMSD is lower than the threshold, A'''
        (A, a), (B, b) = self._Skeleton(confId1), self._Skeleton(confId2)
        # no pairing and rotation can give a lower RMSD than this one
        if np.sqrt(((a - b)**2).mean()) >= threshold:
            return False
        if self._pairing is None:
            self._pairing = Pairing(A, B)
        found = Superpose(A, B, mirror = self.mirror, pairing = self._pairing, below = threshold)
        return found is not None and found.rmsd < threshold

    def RMSD(self, confId1, confId2):
        '''Lowest RMSD found, A'''
        A, B = self._Skeleton(confId1)[0], self._Skeleton(confId2)[0]
        if self._pairing is None:
            self._pairing = Pairing(A, B)
        return Superpose(A, B, mirror = self.mirror, pairing = self._pairing).rmsd


def JoinConformers(X, items):
    '''One complex with conformers of several copies of it, for
    :class:`ConformerComparison`

    Arguments:
        X (mace.Complex): complex; it is not changed
        items (Sequence[Tuple[mace.Complex, int]]): copies and their conformers

    Returns:
        mace.Complex: complex with the conformers 0, 1, ... in the given order
    '''
    Z = deepcopy(X)
    for name in ('mol', 'mol3D', 'mol3Dx'):
        mol = getattr(Z, name)
        mol.RemoveAllConformers()
        for Y, k in items:
            mol.AddConformer(getattr(Y, name).GetConformer(k), assignId = True)

    return Z


#%% Coordination geometry

def _Angle(S, a, b):
    u, v = S.coords[a] - S.coords[S.metal], S.coords[b] - S.coords[S.metal]
    cos = u @ v / np.linalg.norm(u) / np.linalg.norm(v)
    return float(np.degrees(np.arccos(np.clip(cos, -1, 1))))


def CompareSpheres(A, others):
    '''Metal - donor distances and donor - metal - donor angles of several
    structures, for the same donors

    Arguments:
        A (Structure): reference
        others (List[Tuple[Structure, Optional[Superposition]]]): other
            structures with their superpositions on A; None if there is none

    Returns:
        Tuple[List[dict], List[dict]]: distances (A) and angles (degrees):
        "atoms" (label in A) and "values" (A first; None without a partner)
    '''
    distance = lambda S, d: float(np.linalg.norm(S.coords[d] - S.coords[S.metal]))
    distances, angles = [], []
    for a in A.donors:
        distances.append({'atoms': f'{A.symbols[A.metal]}\u2013{A.Label(a)}',
                          'values': [distance(A, a)] +
                                    [distance(B, s.pairs[a]) if s else None for B, s in others]})
    for k, a in enumerate(A.donors):
        for b in A.donors[k+1:]:
            angles.append({'atoms': f'{A.Label(a)}\u2013{A.symbols[A.metal]}\u2013{A.Label(b)}',
                           'values': [_Angle(A, a, b)] +
                                     [_Angle(B, s.pairs[a], s.pairs[b]) if s else None
                                      for B, s in others]})
    return distances, angles


def FirstView(S):
    '''Rotation that shows a structure from its broadest side, slightly
    tilted'''
    X = S.coords[S.nodes]
    w, v = np.linalg.eigh(np.cov((X - X.mean(axis = 0)).T))
    R = np.array([v[:, 2], v[:, 1], v[:, 0]])
    # the signs of the axes are arbitrary: fix them
    for k in range(2):
        if R[k][np.abs(R[k]).argmax()] < 0:
            R[k] *= -1
    R[2] = np.cross(R[0], R[1])
    a, b = np.radians((18, -24))
    Rx = np.array([[1, 0, 0], [0, np.cos(a), -np.sin(a)], [0, np.sin(a), np.cos(a)]])
    Ry = np.array([[np.cos(b), 0, np.sin(b)], [0, 1, 0], [-np.sin(b), 0, np.cos(b)]])
    return Rx @ Ry @ R
