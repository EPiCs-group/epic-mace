'''Schematic drawing of the coordination polyhedron as SVG: the donor atoms as
discs in their positions, and the chelate rings as arcs'''

#%% Imports

import numpy as np


#%% Constants

Ink = '#152238'
BondColor = '#4A5568'
MetalColor = '#8C95A3'
DonorColors = {'H': '#5A6472', 'C': '#3A3F47', 'N': '#2B4FB8', 'O': '#B3261E', 'F': '#0E7C7B',
               'P': '#B5501F', 'S': '#7A6200', 'Cl': '#1E7B3A', 'Br': '#7B3A1E', 'I': '#6B3FA0'}
OtherColor = '#5A6472'

# elevation and azimuth of the view for each geometry, degrees
_Views = {'SP': (62, 20), 'TBP': (22, -12)}
_DefaultView = (25, 30)


#%% Functions

def _View(elevation, azimuth):
    '''Rotation to x right, y up, z towards the viewer'''
    e, a = np.radians(elevation), np.radians(azimuth)
    Rz = np.array([[np.cos(a), -np.sin(a), 0], [np.sin(a), np.cos(a), 0], [0, 0, 1]])
    Rx = np.array([[1, 0, 0], [0, np.cos(e), -np.sin(e)], [0, np.sin(e), np.cos(e)]])
    return np.array([[1, 0, 0], [0, 0, 1], [0, -1, 0]]) @ Rx @ Rz


def ChelatePairs(X):
    '''Pairs of donors that are neighbours in one ligand: the shortest path
    between them outside of the metal has no other donors

    Returns:
        List[Tuple[int, int]]: indices of atoms in X.mol
    '''
    mol = X.mol
    donors = sorted(X._DAs)
    near = {a.GetIdx(): [b.GetIdx() for b in a.GetNeighbors() if b.GetIdx() != X._idx_CA]
            for a in mol.GetAtoms()}
    pairs = []
    for start in donors:
        # breadth-first search that does not go through other donors
        seen, wave = {start}, [start]
        while wave:
            wave = [j for i in wave if i == start or i not in donors
                    for j in near[i] if j not in seen and not seen.add(j)]
        pairs += [(start, end) for end in donors if end > start and end in seen]
    return pairs


def _DonorText(X, idx):
    '''Label and element of a donor; for haptic ligands, eta with the number
    of atoms'''
    atoms = (X._haptic_DAs or {}).get(idx)
    if atoms:
        return '\u03b7', str(len(atoms)), 'C'
    symbol = X.mol.GetAtomWithIdx(idx).GetSymbol()
    return symbol, '', symbol


def Schematic(X, size = 120):
    '''Draws the coordination polyhedron of a stereomer

    Arguments:
        X (mace.Complex): stereomer; conformers are not needed
        size (int): width and height, pixels

    Returns:
        str: SVG image
    '''
    R = _View(*_Views.get(X.geom, _DefaultView))
    points = {}
    for idx, position in X._DAs.items():
        p = X._Geoms[X.geom][position]
        vec = np.array([p.x, p.y, p.z])
        points[idx] = R @ vec/np.linalg.norm(vec)*0.62
    # x to the right, y down
    xy = lambda q: f'{q[0]:.3f} {-q[1]:.3f}'
    arcs, bonds, atoms = [], [], []
    for a, b in ChelatePairs(X):
        p, q = points[a][:2], points[b][:2]
        chord, mid = q - p, (p + q)/2
        if np.linalg.norm(chord) < 1e-6:
            continue
        # away from the metal
        out = mid if np.linalg.norm(mid) > 0.05 else np.array([-chord[1], chord[0]])
        turn = mid + out/np.linalg.norm(out)*0.4
        arcs.append((min(points[a][2], points[b][2]),
                     f'<path d="M{xy(p)} Q{xy(turn)} {xy(q)}" fill="none" stroke="{Ink}" '
                     'stroke-width="0.045"/>'))
    for idx, q in points.items():
        bonds.append((q[2], f'<path d="M0 0 L{xy(q)}" stroke="{BondColor}" stroke-linecap="round" '
                            f'stroke-width="{0.055 + 0.035*q[2]:.3f}"/>'))
        text, index, element = _DonorText(X, idx)
        r = 0.21*(1 + 0.25*q[2])
        color = DonorColors.get(element, OtherColor)
        font = 0.24 if len(text) == 1 else 0.2
        index = f'<tspan font-size="0.14" dy="-0.08">{index}</tspan>' if index else ''
        atoms.append((q[2], f'<circle cx="{q[0]:.3f}" cy="{-q[1]:.3f}" r="{r:.3f}" fill="{color}" '
                            'stroke="#fff" stroke-width="0.025"/>'
                            f'<text x="{q[0]:.3f}" y="{-q[1] + 0.35*font:.3f}" font-size="{font}" '
                            f'text-anchor="middle" font-weight="700" fill="#fff">{text}{index}</text>'))
    layers = [text for layer in (bonds, [(0, f'<circle r="0.13" fill="{MetalColor}" stroke="#fff" '
                                             'stroke-width="0.025"/>')], arcs, atoms)
              for _, text in sorted(layer, key = lambda item: item[0])]

    return (f'<svg xmlns="http://www.w3.org/2000/svg" viewBox="-0.85 -0.85 1.7 1.7" '
            f'width="{size}" height="{size}" font-family="system-ui, Helvetica, Arial, sans-serif">'
            f'{"".join(layers)}</svg>')
