'''Continuous shape measures (CShM) of the coordination polyhedron.

The measure S of a set of donor atoms relative to an ideal polyhedron is

    S = 100 * min sum |q_i - s R p_i|^2 / sum |q_i|^2

where q are the coordinates of the central atom and the donor atoms relative
to their common centroid, p are those of the ideal polyhedron, and the
minimum is taken over the scale s, the rotation R and all assignments of the
donor atoms to the vertices (the central atom is always matched to the centre).
S = 0 is the ideal polyhedron; values are independent of the numbering of
donor atoms, of the orientation and of the size. They are the same for mirror
images: S describes the shape, not the configuration.

References: H. Zabrodsky, S. Peleg, D. Avnir, J. Am. Chem. Soc. 1992, 114,
7843; M. Pinsky, D. Avnir, Inorg. Chem. 1998, 37, 5575. The names of the
polyhedra are those of the program SHAPE; all their M-L distances are equal.
Only the shapes that MACE builds (also with vacant positions) and their usual
alternatives are included, not the whole list of SHAPE.
The near-boundary limit (1.0) and the limit of irregular structures (8.0) are
those of CoordRep (J. Am. Chem. Soc. 2026, 148, 53829, SI, SM3.7 and SM5.5).
'''

#%% Imports

from itertools import permutations

import numpy as np


#%% Constants

# two shapes describe the structure about equally well if their measures
# differ by less than this value
BoundaryMargin = 1.0

# none of the reference shapes describes a structure with a larger measure
IrregularLimit = 8.0


def _Sphere(*angles):
    '''Unit vectors from (polar angle, azimuth) pairs, degrees'''
    out = []
    for theta, phi in np.radians(angles):
        out.append([np.sin(theta) * np.cos(phi), np.sin(theta) * np.sin(phi), np.cos(theta)])
    return np.array(out)


_Tet = float(np.degrees(np.arccos(-1 / 3)))   # 109.47
_Spy = float(np.degrees(np.arccos(-1 / 4)))   # 104.48, spherical square pyramid
_Tpr = float(np.degrees(np.arctan2(2, 3 ** 0.5)))   # 49.11, prism with equal edges

# shape: (class, directions of the vertices). Shapes of one class differ only
# in how far the donors bend away from each other (e.g. a square pyramid with
# the metal in the base or above it) and are not told apart when two
# structures are compared.
Shapes = {
    'L-2'     : ('linear',                _Sphere((0, 0), (180, 0))),
    'vT-2'    : ('bent',                  _Sphere((0, 0), (_Tet, 0))),
    'vOC-2'   : ('bent',                  _Sphere((0, 0), (90, 0))),
    'TP-3'    : ('trigonal planar',       _Sphere((90, 0), (90, 120), (90, 240))),
    'mvOC-3'  : ('T-shaped',              _Sphere((0, 0), (90, 0), (180, 0))),
    'vT-3'    : ('trigonal pyramidal',    _Sphere((0, 0), (_Tet, 0), (_Tet, 120))),
    'fvOC-3'  : ('trigonal pyramidal',    _Sphere((0, 0), (90, 0), (90, 90))),
    'SP-4'    : ('square planar',         _Sphere((90, 0), (90, 90), (90, 180), (90, 270))),
    'T-4'     : ('tetrahedral',           _Sphere((0, 0), (_Tet, 0), (_Tet, 120), (_Tet, 240))),
    'SS-4'    : ('see-saw',               _Sphere((0, 0), (180, 0), (90, 0), (90, 90))),
    'TBPY-5'  : ('trigonal bipyramidal',  _Sphere((0, 0), (180, 0), (90, 0), (90, 120), (90, 240))),
    'vOC-5'   : ('square pyramidal',      _Sphere((0, 0), (90, 0), (90, 90), (90, 180), (90, 270))),
    'SPY-5'   : ('square pyramidal',      _Sphere((0, 0), (_Spy, 0), (_Spy, 90), (_Spy, 180), (_Spy, 270))),
    'OC-6'    : ('octahedral',            _Sphere((0, 0), (180, 0), (90, 0), (90, 90), (90, 180), (90, 270))),
    'TPR-6'   : ('trigonal prismatic',    _Sphere((_Tpr, 0), (_Tpr, 120), (_Tpr, 240),
                                                  (180 - _Tpr, 0), (180 - _Tpr, 120), (180 - _Tpr, 240))),
}


#%% Measures

def _Centered(vecs):
    '''Central atom (at the origin) and donor atoms relative to the centroid'''
    points = np.vstack([np.zeros((1, 3)), np.asarray(vecs, dtype = float)])
    return points - points.mean(axis = 0)


def _Measure(vecs, ref):
    '''CShM of the vectors from the central atom to the donor atoms relative
    to the reference vectors; all assignments are checked'''
    Q, P = _Centered(vecs), _Centered(ref)
    perms = np.array(list(permutations(range(1, len(Q)))))
    perms = np.hstack([np.zeros((len(perms), 1), dtype = int), perms])
    H = np.einsum('ki,nkj->nij', Q, P[perms])
    # largest overlap by a proper rotation; the optimal scale is included
    S = np.linalg.svd(H, compute_uv = False)
    overlap = S[:, 0] + S[:, 1] + np.sign(np.linalg.det(H)) * S[:, 2]
    res = 100 * (1 - overlap.max() ** 2 / ((Q ** 2).sum() * (P ** 2).sum()))

    return max(0.0, float(res))


def ShapeMeasures(vecs):
    '''CShM of a coordination polyhedron relative to all reference shapes
    with the same number of vertices

    Arguments:
        vecs (array-like): N x 3 vectors from the central atom to the donors

    Returns:
        Dict[str, float]: shape => measure, the best shape first; empty if
        there are no reference shapes for this number of donors (they are
        given for 2-6)
    '''
    vecs = np.asarray(vecs, dtype = float).reshape(-1, 3)
    res = {name: _Measure(vecs, ref) for name, (_, ref) in Shapes.items()
           if len(ref) == len(vecs)}

    return dict(sorted(res.items(), key = lambda x: x[1]))


def Describe(vecs):
    '''Nearest reference shape of a coordination polyhedron

    Arguments:
        vecs (array-like): N x 3 vectors from the central atom to the donors

    Returns:
        Optional[dict]: "cn" (number of donors), "shape" and "class" of the
        nearest reference shape, "cshm" (its measure), "margin" (how much
        larger the measure of the best shape of another class is) and
        "measures" (all of them); None if there are no reference shapes
    '''
    measures = ShapeMeasures(vecs)
    if not measures:
        return None
    shape, cshm = next(iter(measures.items()))
    cls = Shapes[shape][0]
    margin = min(val for name, val in measures.items() if Shapes[name][0] != cls) - cshm

    return {'cn': len(vecs), 'shape': shape, 'class': cls, 'cshm': cshm,
            'margin': margin, 'measures': measures}


#%% Conformers

def DonorVectors(X, confId = 0, donors = None):
    '''Vectors from the central atom to the donor atoms of a conformer. A
    haptic ligand is one donor at the centre of its coordinated atoms.

    Arguments:
        X (mace.Complex): complex with conformers
        confId (int): conformer
        donors (Optional[Iterable[int]]): atom indices of the donors to
            use; all donors by default

    Returns:
        np.ndarray: N x 3 array
    '''
    conf = X.mol3Dx.GetConformer(confId)
    pos = lambda idx: np.array(list(conf.GetAtomPosition(idx)))
    CA = pos(X._idx_CA)
    return np.array([np.mean([pos(i) for i in X._haptic_DAs.get(idx) or [idx]], axis = 0) - CA
                     for idx in (X._DAs if donors is None else donors)]).reshape(-1, 3)


def ConformerShape(X, confId = 0, donors = None):
    '''Nearest reference shape of the coordination polyhedron of a conformer;
    see :func:`DonorVectors` for the arguments and :func:`Describe` for the
    result'''
    return Describe(DonorVectors(X, confId, donors))


#%% Comparison

def CompareShapes(start, final):
    '''Compares the coordination polyhedra of two structures of a complex,
    e.g. before and after a geometry optimization

    Arguments:
        start, final (Optional[dict]): results of :func:`Describe`

    Returns:
        Optional[str]: the first of these that applies:

        - "irregular": no reference shape describes the final structure
          (measure of 8 or more), while one did describe the starting one;
        - "boundary": the final structure is between two shapes (their
          measures differ by less than 1), and the starting one was not or
          was nearest to a shape of another class;
        - "changed": the nearest shape is of another class;
        - "kept": none of these.

        None if a structure has no reference shapes or the numbers of
        donors are different
    '''
    if not start or not final or start['cn'] != final['cn']:
        return None
    if final['cshm'] >= IrregularLimit > start['cshm']:
        return 'irregular'
    moved = final['class'] != start['class']
    if final['margin'] < BoundaryMargin and (moved or start['margin'] >= BoundaryMargin):
        return 'boundary'
    if moved:
        return 'changed'

    return 'kept'
