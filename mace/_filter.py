'''Selection of the conformers of a stereomer for a more expensive calculation.

Equal conformers are left out first. If there are still too many, the others are put in an
order: the lowest one is the first, and each next one is the conformer that differs most from all those
before it, with a small penalty for a high energy. The idea to combine the
RMSD and the energy is that of S. Finta, A. V. Kalikadien, E. A. Pidko, J. Chem. Theory Comput. 2025,
21, 5334 (https://doi.org/10.1021/acs.jctc.5c00303), who cluster conformers by the RMSD to the lowest one and the
energy, both scaled with their spread in the ensemble. Here the RMSD of each two conformers is used, with
equal atoms exchanged, and the units are A and kcal/mol for every complex. A longer
selection always contains the shorter one, so that one can continue where one has stopped.

The energy is no limit by default, because the energies of UFF and xTB do not follow those of
DFT: a limit removes conformers that are low with DFT.
'''

#%% Imports

import numpy as np

from ._compare import ConformerComparison


#%% Constants

DefaultRMSD = 0.1           # A
EnergyWeight = 0.1          # A per kcal/mol: 10 kcal/mol count as much as 1 A


#%% Functions

def _Order(D, energies, weight = EnergyWeight):
    '''Order of the conformers for a more expensive calculation

    Arguments:
        D (np.ndarray): RMSD of each two conformers, A
        energies (Sequence[float]): their energies, kcal/mol
        weight (float): penalty for the energy, A per kcal/mol

    Returns:
        List[int]: all conformers, from the most important one
    '''
    penalty = weight*(np.asarray(energies, dtype = float) - np.min(energies))
    out = [int(np.argmin(energies))]
    nearest = D[out[0]].copy()
    while len(out) < len(D):
        gain = nearest - penalty
        gain[out] = -np.inf
        out.append(int(np.argmax(gain)))
        nearest = np.minimum(nearest, D[out[-1]])
    return out


def FilterConformers(X, energies, window = None, rmsd = DefaultRMSD, maximum = None):
    '''Selects the conformers that are different from each other

    Arguments:
        X (mace.Complex): complex with the conformers 0, 1, ...
        energies (Sequence[float]): their energies, kcal/mol
        window (Optional[float]): highest energy relative to the lowest one,
            kcal/mol; None for no limit. Only for energies that follow those of the
            more expensive method, not for UFF and xTB
        rmsd (float): conformers closer than this are equal, A
        maximum (Union[int, float, None]): select no more conformers than
            this; a float is the share of the different conformers, e.g. 0.33

    Returns:
        Tuple[List[Optional[Tuple[str, Optional[int]]]], List[int], float]: for each
        conformer None if it is selected, or the reason why not ("energy",
        "duplicate" or, because of maximum, "similar") and the nearest selected
        conformer; with maximum, the different conformers from the most
        important one, else an empty list; and the largest RMSD between a conformer left out
        because of maximum and the selected one next to it, A
    '''
    share = isinstance(maximum, float)
    if maximum is not None and (maximum <= 0 or share and maximum > 1):
        raise ValueError('the maximum must be a positive number of conformers or a share up to 1.0')
    order = [int(i) for i in np.argsort(energies, kind = 'stable')]
    out = [None]*len(order)
    compare, kept = ConformerComparison(X), []
    for i in order:
        if window is not None and energies[i] - energies[order[0]] > window:
            out[i] = ('energy', None)
            continue
        same = next((j for j in kept if compare.IsClose(j, i, rmsd)), None)
        if same is None:
            kept.append(i)
        else:
            out[i] = ('duplicate', same)
    if maximum is None:
        return out, [], 0.0
    number = int(np.ceil(maximum*len(kept) - 1e-9)) if share else maximum
    D = np.zeros((len(kept), len(kept)))
    for a, i in enumerate(kept):
        for b in range(a):
            D[a, b] = D[b, a] = compare.RMSD(kept[b], i)
    ranked = _Order(D, [energies[i] for i in kept])
    selected, farthest = ranked[:number], 0.0
    for a in ranked[number:]:
        b = min(selected, key = lambda b: D[a, b])
        out[kept[a]] = ('similar', kept[b])
        farthest = max(farthest, float(D[a, b]))
    for i, reason in enumerate(out):
        # the partner of a duplicate can be left out now
        if reason and reason[0] == 'duplicate' and out[reason[1]]:
            out[i] = ('duplicate', out[reason[1]][1])

    return out, [kept[a] for a in ranked], farthest
