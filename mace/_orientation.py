'''Readable labels for donor atoms whose configuration has no CIP descriptor,
e.g. "NH syn to Cl" for the N-H group of a symmetric P-N-P pincer ligand, which
points to one or the other side of the complex. The IUPAC descriptors of such
stereomers are equal (docs/source/iupac.rst). The groups on coordinated S and
Se atoms of chelate ligands are named too, and if the IUPAC configuration index
is not known (ligands that differ only in configuration, e.g. the two S atoms
of an S-N-S pincer), the donor atoms trans to each other.
'''

#%% Imports

import numpy as np


#%% Constants

SynLimit = 70    # largest torsion angle substituent-donor-metal-ligand of a syn arrangement, degrees


#%% Functions

def _DonorName(X, idx):
    '''Short name of a ligand by its donor atom'''
    haptic = X._haptic_DAs.get(idx)
    if haptic:
        symbols = [X.mol3D.GetAtomWithIdx(i).GetSymbol() for i in haptic]
        return 'H\u2082' if symbols == ['H', 'H'] else f'\u03b7{len(haptic)}'
    atom = X.mol3D.GetAtomWithIdx(idx)
    if atom.GetSymbol() == 'C':
        others = [a for a in atom.GetNeighbors() if a.GetIdx() != X._idx_CA]
        if len(others) == 1 and others[0].GetDegree() == 1 and others[0].GetSymbol() in ('O', 'N', 'S'):
            return 'C' + others[0].GetSymbol()
    return atom.GetSymbol()


def _Outside(X, idx):
    '''Neighbour of a donor atom that is not in a chelate ring; None if there
    are none or several'''
    mol, seen_donors = X.mol3D, set(X._DAs)
    out = []
    for start in mol.GetAtomWithIdx(idx).GetNeighbors():
        if start.GetIdx() == X._idx_CA:
            continue
        # does the way through this neighbour lead to another donor atom?
        seen, wave, ring = {idx, X._idx_CA, start.GetIdx()}, [start.GetIdx()], start.GetIdx() in seen_donors
        while wave and not ring:
            wave = [a.GetIdx() for i in wave for a in mol.GetAtomWithIdx(i).GetNeighbors()
                    if a.GetIdx() not in seen and not seen.add(a.GetIdx())]
            ring = any(i in seen_donors for i in wave)
        if not ring:
            out.append(start)
    return out[0] if len(out) == 1 else None


def _GroupName(donor, atom):
    '''"NH", "NMe" or, for all other substituents, "NR"'''
    if atom.GetSymbol() == 'H':
        name = 'H'
    elif atom.GetSymbol() == 'C' and sum(a.GetSymbol() == 'H' for a in atom.GetNeighbors()) == 3:
        name = 'Me'
    else:
        name = 'R'
    return donor.GetSymbol() + name


def _TransPairs(X):
    '''Donor atoms trans to each other, e.g. "trans H\u2013Cl, N\u2013CO, S\u2013S"; None if
    the geometry has none'''
    nears, donors = X._Nears[X.geom], sorted(X._DAs)
    if X.geom not in ('OH', 'SP'):
        return None
    pairs = [sorted((_DonorName(X, i), _DonorName(X, j))) for n, i in enumerate(donors) for j in donors[n+1:]
             if X._DAs[j] not in nears[X._DAs[i]]]

    return 'trans ' + ', '.join('\u2013'.join(pair) for pair in sorted(pairs)) if pairs else None


def OrientationLabel(X, confId = 0):
    '''Tells to which ligands the substituents of the donor atoms without a
    CIP descriptor, and of coordinated S and Se atoms, point

    Arguments:
        X (mace.Complex): complex with conformers
        confId (int): conformer

    Returns:
        Optional[str]: e.g. "NH syn to Cl"; None if there are no such atoms
    '''
    D = X.GetIUPACDescriptor()
    order = X._GetExportOrder()
    idxs = [order[n] for n in D.get('unlabelled_atoms') or []]
    unresolved = D['status'] == 'unresolved'
    for idx in sorted(X._DAs):
        atom = X.mol.GetAtomWithIdx(idx)
        # the N atom between two S atoms of opposite configuration has a
        # descriptor (r or s), which does not tell the side
        if idx not in idxs and not atom.GetIsAromatic() and \
           (atom.GetSymbol() in ('S', 'Se') and X.mol3D.GetAtomWithIdx(idx).GetDegree() == 3 or
            unresolved and atom.GetSymbol() == 'N' and X.mol3D.GetAtomWithIdx(idx).GetDegree() == 4):
            idxs.append(idx)
    idxs.sort(key = order.index)
    conf = X.mol3Dx.GetConformer(confId)
    pos = lambda idx: np.array(list(conf.GetAtomPosition(idx)))
    center, labels = pos(X._idx_CA), []
    for idx in idxs:
        atom = _Outside(X, idx) if idx in X._DAs else None
        if atom is None:
            continue
        axis = center - pos(idx)
        axis /= np.linalg.norm(axis)
        across = lambda vec: vec - vec.dot(axis)*axis
        a = across(pos(atom.GetIdx()) - pos(idx))
        near, names = set(), {_DonorName(X, other) for other in X._DAs if other != idx}
        for other in X._DAs:
            vec = pos(other) - center
            # the donor atom itself and the one opposite to it have no direction
            if other == idx or abs(vec.dot(axis)) > 0.8*np.linalg.norm(vec):
                continue
            b = across(vec)
            angle = np.degrees(np.arccos(np.clip(a.dot(b)/np.linalg.norm(a)/np.linalg.norm(b), -1, 1)))
            if angle < SynLimit:
                near.add(_DonorName(X, other))
        # among equal donor atoms the label would tell nothing
        if near and near != names:
            labels.append(f'{_GroupName(X.mol3D.GetAtomWithIdx(idx), atom)} syn to {"/".join(sorted(near))}')
    out = [_TransPairs(X)] if unresolved and _TransPairs(X) else []
    for label in dict.fromkeys(labels):
        n = labels.count(label)
        out.append(f'{n}\u00d7 {label}' if n > 1 else label)

    return ', '.join(out) or None


def SameSide(label, other):
    '''Do two labels of a stereomer mean the same? A group between two
    ligands is closer to one of them in some conformers ("NH syn to CO" and
    "NH syn to CO/Cl"); a group that is turned over shares none of them.'''
    if not label or not other:
        return label == other
    def split(text):
        items = []
        for item in text.split(', '):
            n, name = item.split('\u00d7 ') if '\u00d7 ' in item else (1, item)
            items += [name.split(' syn to ')]*int(n)
        return items
    same = lambda x, y: x == y or len(x) == len(y) == 2 and x[0] == y[0] and \
                        bool(set(x[1].split('/')) & set(y[1].split('/')))
    a, b = split(label), split(other)
    if len(a) != len(b):
        return False
    # the order of equal groups (e.g. two SR) has no meaning
    for x in a:
        match = next((y for y in b if same(x, y)), None)
        if match is None:
            return False
        b.remove(match)
    return True
