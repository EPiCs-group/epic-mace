'''Ferrocene and other metallocene units inside a ligand

A metallocene unit is a metal atom between two rings of a ligand (C5 or C6)
that is not the central atom of the complex: ferrocenyl phosphines such as
dppf and Josiphos.

Notation
    However the unit is written, it is brought to one form on reading: the
    metal has a single bond to every atom of both rings, the ring atoms are
    neutral and have single bonds only. In this form all atoms of a ring are
    equivalent, the total charge is unchanged, and each ring atom has four
    neighbours. See :func:`_NormaliseSandwiches`.

Planar chirality
    A ring atom with four neighbours can bear a chiral tag, so the face of
    the ring that is bound to the metal is stored in the tags of the
    substituted ring atoms. The tags of one ring are not independent; the
    functions of this module set all of them from one sign, the face
    (:func:`_GetFace`, :func:`_SetFace`).

3D model
    Force field and distance geometry have no description of a metallocene.
    They get a molecule in which the metal is not bonded and the rings are
    aromatic (:func:`_GetModel`), and the shape of the unit comes from a
    template: two flat, parallel regular rings at a fixed distance from the
    metal, free to rotate against each other.
'''

#%% Imports

from itertools import product

import numpy as np
from rdkit import Chem
from rdkit.Geometry.rdGeometry import Point3D

from ._parameters import params


#%% Parameters

_SINGLE = Chem.BondType.SINGLE
_CCW = Chem.ChiralType.CHI_TETRAHEDRAL_CCW
_CW = Chem.ChiralType.CHI_TETRAHEDRAL_CW
_NoTag = Chem.ChiralType.CHI_UNSPECIFIED

# metals of the units: d and f elements
_Metals = frozenset(params.HapticRcov) - {6}


#%% Recognition

class _Unit():
    '''Metallocene unit: "metal" (index of the atom) and "rings" (two lists
    of ring atoms in the order of the ring)'''
    
    __slots__ = ('metal', 'rings')
    
    def __init__(self, metal, rings):
        self.metal = metal
        self.rings = [list(ring) for ring in rings]


def _WithoutMetals(mol):
    '''Copy of the molecule without the bonds of metal atoms, and its rings'''
    ed = Chem.RWMol(mol)
    for bond in list(mol.GetBonds()):
        if bond.GetBeginAtom().GetAtomicNum() in _Metals or bond.GetEndAtom().GetAtomicNum() in _Metals:
            ed.RemoveBond(bond.GetBeginAtomIdx(), bond.GetEndAtomIdx())
    free = ed.GetMol()
    rings = [list(ring) for ring in Chem.GetSymmSSSR(free)]
    rings = [ring for ring in rings if len(ring) in (5, 6) and
             all(free.GetAtomWithIdx(idx).GetAtomicNum() == 6 for idx in ring)]
    
    return free, rings


def _FindUnits(mol):
    '''Metallocene units of a molecule in the normal form
    
    Arguments:
        mol (Type[Chem.Mol]): molecule
    
    Returns:
        List[_Unit]: units
    '''
    metals = [a for a in mol.GetAtoms() if a.GetAtomicNum() in _Metals and a.GetDegree() >= 10]
    if not metals:
        return []
    free, rings = _WithoutMetals(mol)
    units = []
    for metal in metals:
        if any(b.GetBondType() != _SINGLE for b in metal.GetBonds()):
            continue
        bonded = {a.GetIdx() for a in metal.GetNeighbors()}
        own = [ring for ring in rings if set(ring) <= bonded]
        if len(own) == 2 and len(bonded) == len(own[0]) + len(own[1]) == len(set(own[0] + own[1])):
            units.append(_Unit(metal.GetIdx(), own))
    
    return units


def _IsDonor(atom):
    '''True for a ring atom that is a donor atom of the ligand, [C-:1]:
    atom map number, negative charge, no hydrogen and no substituent'''
    return bool(atom.GetAtomMapNum()) and atom.GetFormalCharge() == -1 and \
           not atom.GetTotalNumHs() and \
           sum(a.GetAtomicNum() not in _Metals for a in atom.GetNeighbors()) == 2


def _IsPiRing(mol, ring, complete):
    '''True if the ring is written as a cyclopentadienyl or arene ring:
    aromatic bonds, two (C5) or three (C6) double bonds, or only single bonds
    between atoms that all have explicit bonds to the metal or are written
    as radicals (complete). A cyclopentyl or cyclopentenyl ring is not one.'''
    types = [mol.GetBondBetweenAtoms(idx, ring[i - 1]).GetBondType() for i, idx in enumerate(ring)]
    if all(t == Chem.BondType.AROMATIC for t in types):
        return True
    double = sum(t == Chem.BondType.DOUBLE for t in types)
    if any(t not in (_SINGLE, Chem.BondType.DOUBLE) for t in types):
        return False
    
    return double == len(ring)//2 or double == 0 and complete


def _CheckBridge(mol, unit_metal, rings):
    '''Raises ValueError if the two rings are bonded to each other or
    bridged by one or two atoms: such a unit is tilted and cannot be built
    from the template of parallel rings'''
    first, second = set(rings[0]), set(rings[1])
    skip = first | {unit_metal}
    reach = first
    for n in range(3):
        reach = {a.GetIdx() for idx in reach for a in mol.GetAtomWithIdx(idx).GetNeighbors()
                 if a.GetIdx() not in skip and a.GetAtomicNum() not in _Metals}
        if reach & second:
            raise ValueError('Bad SMILES: metallocene units with rings that are bonded to each other or '
                             'bridged by one or two atoms (ansa-metallocenes) are not supported')
        skip |= reach


def _FreeCpRings(mol, rings):
    '''Cyclopentadienyl rings without a metal: an anion or a ring of five
    atoms with unpaired electrons, e.g. [CH-]1C=CC=C1 and
    [CH]1[CH][CH][CH][CH]1'''
    out = []
    for ring in rings:
        atoms = [mol.GetAtomWithIdx(idx) for idx in ring]
        if len(ring) != 5 or any(a.GetAtomMapNum() and not _IsDonor(a) for a in atoms):
            continue
        if any(n.GetAtomicNum() in _Metals or n.GetAtomicNum() == 0 and n.GetAtomMapNum()
               for a in atoms for n in a.GetNeighbors()):
            continue
        anion = sum(a.GetFormalCharge() for a in atoms if not _IsDonor(a)) == -1 and \
                _IsPiRing(mol, ring, False)
        radical = all(a.GetNoImplicit() and not a.GetIsAromatic() and
                      a.GetDegree() + a.GetNumExplicitHs() == 3 and
                      all(b.GetBondType() == _SINGLE for b in a.GetBonds()) for a in atoms)
        if anion or radical:
            out.append(ring)
    
    return out


def _NormaliseSandwiches(mol):
    '''Finds metallocene units in a molecule that is not sanitized yet and
    writes them in the normal form. Recognised notations:
    
      - bonds from the metal to all atoms of the rings, ordinary or dative;
      - bonds from the metal to one or several atoms of each C5 ring, ordinary
        or dative, e.g. [CH-]1(->[Fe+2]<-[CH-]2C=CC=C2)C=CC=C1;
      - separate ions or radicals, [CH-]1C=CC=C1.[CH-]1C=CC=C1.[Fe+2], if the
        molecule has one metal atom for them.
    
    A metal atom with any other neighbour is not touched. A ring atom that
    is a donor atom, [C-:1], stays an anion without hydrogen. Rings that are
    not cyclopentadienyl or arene rings (cyclopentyl) are not touched.
    
    Arguments:
        mol (Type[Chem.Mol]): molecule
    
    Returns:
        Type[Chem.Mol]: the same molecule if it has no such units, or a new one
    '''
    metals = [a for a in mol.GetAtoms() if a.GetAtomicNum() in _Metals]
    if not metals:
        return mol
    free, rings = _WithoutMetals(mol)
    found = []
    for metal in metals:
        bonded = {a.GetIdx() for a in metal.GetNeighbors()}
        if not bonded or metal.GetAtomMapNum() and not all(
                b.GetBondType() == _SINGLE for b in metal.GetBonds()):
            continue
        own = [ring for ring in rings if bonded & set(ring) and
               (len(ring) == 5 or set(ring) <= bonded)]
        # fused rings: a ring with all atoms bonded to the metal comes first
        if len(own) > 2:
            full = [ring for ring in own if set(ring) <= bonded]
            own = full if len(full) == 2 else own
        if len(own) != 2 or set(own[0]) & set(own[1]) or not bonded <= set(own[0] + own[1]):
            continue
        complete = len(bonded) == len(own[0] + own[1])
        if not all(_IsPiRing(mol, ring, complete) for ring in own):
            continue
        atoms = [mol.GetAtomWithIdx(idx) for ring in own for idx in ring]
        normal = complete and \
                 all(b.GetBondType() == _SINGLE for b in metal.GetBonds()) and \
                 all(mol.GetBondBetweenAtoms(idx, ring[i - 1]).GetBondType() == _SINGLE
                     for ring in own for i, idx in enumerate(ring)) and \
                 not any(a.GetIsAromatic() or a.GetFormalCharge() != (-1 if _IsDonor(a) else 0)
                         for a in atoms)
        if normal:
            _CheckBridge(mol, metal.GetIdx(), own)
            continue
        found.append( (metal.GetIdx(), own) )
    # separate ions
    alone = [a.GetIdx() for a in metals if not a.GetDegree() and not a.GetAtomMapNum()]
    if alone:
        cps = _FreeCpRings(mol, rings)
        if len(alone) == 1 and len(cps) == 2:
            found.append( (alone[0], cps) )
        elif len(alone) > 1 and len(cps) == 2*len(alone):
            raise ValueError('Bad SMILES: it is not clear which rings belong to which metal atom of the '
                             'metallocene units; bond each metal atom to its two rings, for example '
                             '[CH-]1(->[Fe+2]<-[CH-]2C=CC=C2)C=CC=C1')
    if not found:
        return mol
    ed = Chem.RWMol(mol)
    for idx_M, own in found:
        _CheckBridge(mol, idx_M, own)
        metal = ed.GetAtomWithIdx(idx_M)
        charge = metal.GetFormalCharge()
        for ring in own:
            members = set(ring)
            unsaturated = (Chem.BondType.DOUBLE, Chem.BondType.AROMATIC)
            for other in rings:
                if len(members & set(other)) == 2 and any(
                        ed.GetBondBetweenAtoms(other[i - 1], idx).GetBondType() in unsaturated
                        for i, idx in enumerate(other) if not {idx, other[i - 1]} & members):
                    raise ValueError('Bad SMILES: indenyl and other fused aromatic rings are not '
                                     'supported in a metallocene unit')
            for idx in ring:
                atom = ed.GetAtomWithIdx(idx)
                outer = [b for b in atom.GetBonds()
                         if b.GetOtherAtomIdx(idx) not in members and b.GetOtherAtomIdx(idx) != idx_M]
                if len(outer) > 1 or any(b.GetBondType() == Chem.BondType.DOUBLE for b in outer):
                    raise ValueError('Bad SMILES: an atom of a metallocene ring can have only one '
                                     'substituent, with a single bond')
                for b in outer: # an implicit bond between two aromatic atoms
                    if b.GetBondType() == Chem.BondType.AROMATIC:
                        b.SetBondType(_SINGLE)
                        b.SetIsAromatic(False)
                # a ring atom that is a donor atom keeps its lone pair: [C-:1]
                donor = _IsDonor(atom)
                charge += atom.GetFormalCharge() + donor
                atom.SetFormalCharge(-1 if donor else 0)
                atom.SetNumRadicalElectrons(0)
                atom.SetIsAromatic(False)
                atom.SetNoImplicit(True)
                atom.SetNumExplicitHs(0 if outer or donor else 1)
                bond = ed.GetBondBetweenAtoms(idx, idx_M)
                if bond is None:
                    # a tag without a bond to the metal has no meaning
                    atom.SetChiralTag(_NoTag)
            for i, idx in enumerate(ring):
                bond = ed.GetBondBetweenAtoms(idx, ring[i - 1])
                bond.SetBondType(_SINGLE)
                bond.SetIsAromatic(False)
                bond = ed.GetBondBetweenAtoms(idx, idx_M)
                if bond is None:
                    ed.AddBond(idx, idx_M, _SINGLE)
                else:
                    bond.SetBondType(_SINGLE)
                    bond.SetIsAromatic(False)
        metal.SetFormalCharge(charge)
        metal.SetNumRadicalElectrons(0)
        metal.SetNoImplicit(True)
    mol = ed.GetMol()
    mol.UpdatePropertyCache(strict = False)
    
    return mol


#%% Planar chirality

def _Outer(mol, unit, ring, idx):
    '''Substituent of a ring atom (index), None for a hydrogen that is not an
    atom of the molecule'''
    for a in mol.GetAtomWithIdx(idx).GetNeighbors():
        if a.GetIdx() != unit.metal and a.GetIdx() not in ring:
            return a.GetIdx()
    
    return None


def _Substituted(mol, unit, ring):
    '''Ring atoms with a substituent other than hydrogen'''
    out = []
    for idx in ring:
        i = _Outer(mol, unit, ring, idx)
        if i is not None and (mol.GetAtomWithIdx(i).GetAtomicNum() != 1 or mol.GetAtomWithIdx(i).GetIsotope()):
            out.append(idx)
    
    return out


def _LocalSign(mol, unit, ring, idx):
    '''Sign that relates the chiral tag of a ring atom to the face of the
    ring: parity of its neighbours relative to the order metal, preceding ring
    atom, next ring atom, substituent (a hydrogen that is not an atom is last)'''
    k = ring.index(idx)
    outer = _Outer(mol, unit, ring, idx)
    ref = [unit.metal, ring[k - 1], ring[(k + 1) % len(ring)]] + ([] if outer is None else [outer])
    seq = [ref.index(b.GetOtherAtomIdx(idx)) for b in mol.GetAtomWithIdx(idx).GetBonds()]
    sign = 1
    for i in range(len(seq)):
        for j in range(i + 1, len(seq)):
            if seq[i] > seq[j]:
                sign = -sign
    
    return sign


def _GetFace(mol, unit, ring):
    '''Face of the ring bound to the metal: +1 if, seen from the metal, the
    atoms of the list "ring" follow clockwise, -1 if anticlockwise, None if
    it is not specified. Raises ValueError if the tags of the ring atoms
    contradict each other'''
    signs = set()
    for idx in ring:
        tag = mol.GetAtomWithIdx(idx).GetChiralTag()
        if tag in (_CCW, _CW):
            signs.add((1 if tag == _CCW else -1)*_LocalSign(mol, unit, ring, idx))
    if len(signs) > 1:
        raise ValueError('Bad SMILES: chiral tags of the atoms of a metallocene ring contradict each other; '
                         'one tag per ring is enough')
    
    return signs.pop() if signs else None


def _SetFace(mol, unit, ring, face):
    '''Sets (in place) the tags of the ring atoms from the face (None: no tags)'''
    for idx in ring:
        mol.GetAtomWithIdx(idx).SetChiralTag(_NoTag)
    if face is None:
        return
    for idx in _Substituted(mol, unit, ring):
        sign = face*_LocalSign(mol, unit, ring, idx)
        mol.GetAtomWithIdx(idx).SetChiralTag(_CCW if sign > 0 else _CW)


def _IsPlanarChiral(mol, unit, ring):
    '''True if the two faces of the ring give different molecules: the
    sequence of its substituents has no mirror axis. Isotopic labels of donor
    atoms and the stereochemistry of the substituents are taken into account'''
    if len(_Substituted(mol, unit, ring)) < 2:
        return False
    from ._smiles_parsing import _SingleBondCopy
    copy = _SingleBondCopy(mol)
    _SetFace(copy, unit, ring, None)
    Chem.AssignStereochemistry(copy, cleanIt = True, force = True)
    ranks = list(Chem.CanonicalRankAtoms(copy, breakTies = False))
    seq = [ranks[idx] for idx in ring]
    back = seq[::-1]
    
    return not any(back[k:] + back[:k] == seq for k in range(len(seq)))


def _NormaliseFaces(mol):
    '''Makes the tags of all metallocene rings consistent (in place): a tag on
    every substituted atom of a planar-chiral ring with a known face, and no
    tags on the other rings'''
    for unit in _FindUnits(mol):
        for ring in unit.rings:
            face = _GetFace(mol, unit, ring)
            if face is not None:
                _SetFace(mol, unit, ring, face if _IsPlanarChiral(mol, unit, ring) else None)


def _FaceCombinations(mol):
    '''All combinations of faces for the rings with two or more substituents
    whose face is not specified
    
    Returns:
        List[Type[Chem.Mol]]: copies of the molecule
    '''
    free = [(unit, ring) for unit in _FindUnits(mol) for ring in unit.rings
            if len(_Substituted(mol, unit, ring)) > 1 and _GetFace(mol, unit, ring) is None]
    out = []
    for faces in product((1, -1), repeat = len(free)):
        m = Chem.Mol(mol)
        for (unit, ring), face in zip(free, faces):
            _SetFace(m, unit, ring, face)
        _NormaliseFaces(m)
        out.append(m)
    
    return out


#%% 3D model

def _GetHeight(metal, n):
    '''Distance from the metal to the plane of a ring of n atoms'''
    if (metal, n) in params.SandwichDist:
        return params.SandwichDist[(metal, n)]
    d = params.HapticRcov[metal] + params.HapticRcov[6]
    
    return (d**2 - params.SandwichR[n]**2)**0.5


def _GetModel(mol, units):
    '''Molecule for the force field and for the distance bounds: the metal
    atoms of the units are not bonded and have no parameters (dummy atoms),
    their rings are aromatic. Indexes of atoms are the same
    
    Arguments:
        mol (Type[Chem.Mol]): complex with hydrogens and helper dummies
        units (List[_Unit]): its metallocene units
    '''
    ed = Chem.RWMol(mol)
    ed.RemoveAllConformers()
    for unit in units:
        for ring in unit.rings:
            for idx in ring:
                ed.RemoveBond(idx, unit.metal)
                ed.GetAtomWithIdx(idx).SetChiralTag(_NoTag)
                ed.GetAtomWithIdx(idx).SetNoImplicit(True)
            # Lewis structure: two double bonds (and an anion) or three
            for k in range(1, len(ring) - 1, 2):
                ed.GetBondBetweenAtoms(ring[k], ring[k + 1]).SetBondType(Chem.BondType.DOUBLE)
            if len(ring) == 5:
                ed.GetAtomWithIdx(ring[0]).SetFormalCharge(-1)
            else:
                ed.GetBondBetweenAtoms(ring[0], ring[-1]).SetBondType(Chem.BondType.DOUBLE)
        metal = ed.GetAtomWithIdx(unit.metal)
        metal.SetAtomicNum(0)
        metal.SetFormalCharge(0)
        metal.SetNoImplicit(True)
    model = ed.GetMol()
    from ._smiles_parsing import _SanitizeFlags
    Chem.SanitizeMol(model, _SanitizeFlags())
    
    return model


def _GetEmbedModel(mol, model, units):
    '''Molecule for the distance geometry: the model, in which the metal is
    bonded to the ring atoms with a chiral tag, so that RDKit places it on the
    right side of the ring'''
    ed = Chem.RWMol(model)
    for unit in units:
        for ring in unit.rings:
            face = _GetFace(mol, unit, ring)
            if face is None:
                continue
            for idx in _Substituted(mol, unit, ring):
                ed.AddBond(idx, unit.metal, _SINGLE)
                sign = face*_LocalSign(ed, unit, ring, idx)
                ed.GetAtomWithIdx(idx).SetChiralTag(_CCW if sign > 0 else _CW)
    out = ed.GetMol()
    out.UpdatePropertyCache(strict = False)
    Chem.FastFindRings(out)
    
    return out


def _GetTargets(mol, metal, unit):
    '''Distances of the template of the unit
    
    Arguments:
        mol (Type[Chem.Mol]): complex with hydrogens
        metal (int): atomic number of the metal
        unit (_Unit): metallocene unit
    
    Returns:
        List[Tuple[int, int, float, float, str]]: pairs of atoms, their least
            and largest distances, and the kind: "metal" (metal-ring),
            "ring", "rings" (between the rings; the range covers
            all twist angles), and "sub" (position of the substituents in the
            plane of the ring)
    '''
    out = []
    pt = Chem.GetPeriodicTable()
    hs = [_GetHeight(metal, len(ring)) for ring in unit.rings]
    Rs = [params.SandwichR[len(ring)] for ring in unit.rings]
    for ring, h, R in zip(unit.rings, hs, Rs):
        n = len(ring)
        members = set(ring)
        for i, idx in enumerate(ring):
            d = (h**2 + R**2)**0.5
            out.append( (idx, unit.metal, d, d, 'metal') )
            for j in range(i + 1, n):
                d = 2*R*np.sin(np.pi*(j - i)/n)
                out.append( (idx, ring[j], d, d, 'ring') )
            for outer in mol.GetAtomWithIdx(idx).GetNeighbors():
                if outer.GetIdx() in members or outer.GetIdx() == unit.metal:
                    continue
                Z = outer.GetAtomicNum()
                b = 1.08 if Z == 1 else 0.74 + pt.GetRcovalent(Z if Z else 6)
                tol = 0.05 if Z == 1 else 0.12
                d = (h**2 + (R + b)**2)**0.5
                out.append( (outer.GetIdx(), unit.metal, d - tol, d + tol, 'sub') )
    # the shortest distance between atoms of parallel rings is that of
    # eclipsed atoms, the longest that of atoms on the opposite sides
    H = hs[0] + hs[1]
    dmin = (H**2 + (Rs[0] - Rs[1])**2)**0.5
    dmax = (H**2 + (Rs[0] + Rs[1])**2)**0.5
    for i in unit.rings[0]:
        for j in unit.rings[1]:
            out.append( (i, j, dmin, dmax, 'rings') )
    
    return out


def _SetBounds(X, mol, metals, units):
    '''Sets (in place) the distance bounds of the metallocene units'''
    Hs = [a.GetAtomicNum() == 1 for a in mol.GetAtoms()]
    for unit, Z in zip(units, metals):
        M = unit.metal
        for i in range(mol.GetNumAtoms()):
            if i != M:
                X[max(i, M)][min(i, M)] = 2.4 if Hs[i] else 2.8
                X[min(i, M)][max(i, M)] = 1000.0
        for i, j, dmin, dmax, kind in _GetTargets(mol, Z, unit):
            tol = 0.05 if kind == 'sub' else 0.02
            X[min(i, j)][max(i, j)] = dmax + tol
            X[max(i, j)][min(i, j)] = max(dmin - tol, 0.1)


def _TemplateCoords(metal, unit, faces, twist):
    '''Coordinates of the template: metal in the origin, first ring above
    
    Arguments:
        metal (int): atomic number of the metal
        unit (_Unit): metallocene unit
        faces (Tuple[int, int]): faces of the rings
        twist (float): angle between the first atoms of the rings, radians
    
    Returns:
        np.ndarray: positions of the metal, the first and the second ring
    '''
    coords = [[0.0, 0.0, 0.0]]
    for k, (ring, face) in enumerate(zip(unit.rings, faces)):
        n = len(ring)
        z = _GetHeight(metal, n)*(1 if k == 0 else -1)
        # seen from the metal, i.e. from below for the ring above
        turn = face if k == 0 else -face
        for i in range(n):
            a = turn*2*np.pi*i/n + (twist if k else 0.0)
            coords.append([params.SandwichR[n]*np.cos(a), params.SandwichR[n]*np.sin(a), z])
    
    return np.array(coords)


def _Fit(P, Q):
    '''Places the points P over Q by rotation and translation
    
    Returns:
        Tuple[np.ndarray, float]: new positions and the RMSD
    '''
    p0, q0 = P.mean(axis = 0), Q.mean(axis = 0)
    U, _, Vt = np.linalg.svd((P - p0).T @ (Q - q0))
    D = np.diag([1.0, 1.0, np.sign(np.linalg.det(U @ Vt))])
    new = (P - p0) @ (U @ D @ Vt) + q0
    
    return new, float(np.sqrt(((new - Q)**2).sum(axis = 1).mean()))


def _FaceFrom3D(pos, unit, ring):
    '''Face of the ring in the given coordinates, see _GetFace'''
    v = pos[ring] - pos[unit.metal]
    turn = sum(np.dot(np.cross(v[i - 1], v[i]), v.mean(axis = 0)) for i in range(len(ring)))
    
    # anticlockwise around the axis from the metal to the ring is clockwise when
    # seen from the metal
    return 1 if turn > 0 else -1


def _PlaceTemplate(conf, metal, unit):
    '''Replaces the atoms of the unit in a conformer by the template with the
    twist angle that fits them best
    
    Returns:
        float: RMSD of the replaced atoms
    '''
    idxs = [unit.metal] + unit.rings[0] + unit.rings[1]
    pos = conf.GetPositions()
    faces = [_FaceFrom3D(pos, unit, ring) for ring in unit.rings]
    best = None
    for twist in np.radians(np.arange(0, 360, 4)):
        new, rms = _Fit(_TemplateCoords(metal, unit, faces, twist), pos[idxs])
        if best is None or rms < best[1]:
            best = (new, rms)
    for idx, p in zip(idxs, best[0]):
        conf.SetAtomPosition(idx, Point3D(*[float(_) for _ in p]))
    
    return best[1]


def _CheckShape(mol, metals, units, pos):
    '''Checks the units in the given coordinates
    
    Returns:
        Optional[str]: the problem, None if there is none
    '''
    for unit, Z in zip(units, metals):
        symbol = mol.GetAtomWithIdx(unit.metal).GetSymbol()
        for ring in unit.rings:
            face = _GetFace(mol, unit, ring)
            if face is not None and _FaceFrom3D(pos, unit, ring) != face:
                return f'the wrong face of a ring is bound to {symbol} (planar chirality)'
        for i, j, dmin, dmax, kind in _GetTargets(mol, Z, unit):
            if kind == 'sub':
                continue
            d = float(np.linalg.norm(pos[i] - pos[j]))
            if not dmin - 0.15 < d < dmax + 0.15:
                return f'distorted metallocene unit of {symbol}: distance {d:.2f} A instead of ' \
                       f'{dmin:.2f}-{dmax:.2f} A'
    
    return None
