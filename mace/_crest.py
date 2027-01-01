'''Search for conformers with CREST, the program of the Grimme group that
samples the conformers of a molecule with metadynamics on the GFN2-xTB or
GFN1-xTB energy surface.

CREST is a separate program (``conda install -c conda-forge crest``, Linux and
macOS). It knows neither the stereochemistry of a complex nor its donor atoms, and at the
temperature of the dynamics a complex can rearrange. Its structures
are therefore optimized once more with the same xTB method to the convergence threshold of
MACE, and those that are not the same stereomer any more are taken out
(:func:`SameStereomer`).
'''

#%% Imports

import os
import re
import shutil
import signal
import subprocess
import tempfile
import time
from copy import deepcopy
from itertools import combinations

import numpy as np
from rdkit import Chem

from . import _shape, _uma, _xtb
from ._compare import ConformerComparison, JoinConformers


#%% Constants

# effort of the search: name => option of CREST
Efforts = {'normal': [], 'quick': ['--quick'], 'squick': ['--squick'], 'mquick': ['--mquick']}
DefaultWindow = 6.0         # kcal/mol
Fmax = 0.05                 # eV/A, of the optimization of its structures
Duplicate = 0.1             # A, RMSD
MaxMatches = 50             # exchanges of equal atoms for one assignment of the donor atoms
ForceConstant = 0.05        # Hartree/Bohr^2, of the restraints of the coordination polyhedron


class CRESTError(Exception):
    '''CREST is not installed or has failed'''


#%% The program

def FindCREST(program = 'crest'):
    '''Checks that CREST can be started

    Arguments:
        program (str): name or path of the program

    Returns:
        Tuple[str, str]: full path and version, e.g. "3.0.2"
    '''
    path = shutil.which(program)
    if path is None:
        raise CRESTError(f'the program CREST is not found ({program}). Install it with "conda install '
                         '-c conda-forge crest" (Linux, macOS on Apple silicon) or give its path with --crest. There is '
                         'no version for Windows; use the Windows Subsystem for Linux')
    try:
        text = subprocess.run([path, '--version'], stdout = subprocess.PIPE, stderr = subprocess.STDOUT,
                              timeout = 60).stdout.decode(errors = 'replace')
    except (OSError, subprocess.SubprocessError) as e:
        raise CRESTError(f'CREST cannot be started: {e}') from e
    found = re.search(r'Version\s+(\d[\w.]*)', text)
    if not found:
        raise CRESTError(f'{path} is not CREST, or it does not work')

    return path, found.group(1)


def _Stop(process):
    '''Stops CREST and the programs that it has started'''
    for sig in ('SIGTERM', 'SIGKILL'):
        if process.poll() is not None:
            return
        try:
            os.killpg(process.pid, getattr(signal, sig))
        except (AttributeError, ProcessLookupError):
            process.kill()
        try:
            process.wait(10)
        except subprocess.TimeoutExpired:
            pass


def _Reason(log):
    '''Explains why CREST has stopped'''
    if 'topology change was seen in the initial geometry optimization' in log:
        return 'bonds of the starting structure changed in its first optimization with xTB'
    lines = [line.strip() for line in log.splitlines() if line.strip()]
    return 'last lines of its output: ' + ' | '.join(lines[-3:])


def RunCREST(atoms, method = _xtb.Models[0], effort = 'normal', window = DefaultWindow,
             threads = None, program = 'crest', callback = None, pairs = ()):
    '''Runs CREST for one structure in a temporary directory

    Arguments:
        atoms (ase.Atoms): structure with "charge" and "spin" (multiplicity)
            in atoms.info
        method (str): "GFN2-xTB" or "GFN1-xTB"
        effort (str): "normal", "quick", "squick" or "mquick"
        window (float): highest relative energy of a conformer, kcal/mol
        threads (Optional[int]): number of CPU cores; all by default
        program (str): name or path of CREST
        callback (Optional[Callable[[], None]]): called every second; an
            exception raised by it stops CREST
        pairs (Sequence[Tuple[int, int]]): pairs of atoms (from 0) that are
            held near their distance in the structure

    Returns:
        Tuple[List[np.ndarray], List[float]]: coordinates in A and energies in
        Hartree, from the lowest one
    '''
    from ase.io import read
    path, _ = FindCREST(program)
    name = _xtb.ModelName(method)
    if name is None:
        raise ValueError(f'CREST is used with {" or ".join(_xtb.Models)}, not with {method}')
    if effort not in Efforts:
        raise ValueError(f'Unknown effort "{effort}"; known: {", ".join(Efforts)}')
    threads = threads or os.cpu_count() or 1
    command = [path, 'in.xyz', '--gfn' + name[3], '--chrg', str(atoms.info['charge']),
               '--uhf', str(atoms.info['spin'] - 1), *Efforts[effort],
               '--ewin', str(window), '-T', str(threads)]
    env = dict(os.environ)
    # CREST has threads of its own
    env['OPENBLAS_NUM_THREADS'] = '1'
    env.setdefault('OMP_STACKSIZE', '1G')
    with tempfile.TemporaryDirectory(prefix = 'mace-crest-') as folder:
        with open(os.path.join(folder, 'in.xyz'), 'w', encoding = 'utf-8') as outf:
            outf.write(f'{len(atoms)}\n\n')
            for symbol, xyz in zip(atoms.get_chemical_symbols(), atoms.get_positions()):
                outf.write('{:2s} {:14.8f} {:14.8f} {:14.8f}\n'.format(symbol, *xyz))
        if pairs:
            with open(os.path.join(folder, 'restraints.inp'), 'w', encoding = 'utf-8') as outf:
                outf.write(f'$constrain\n  force constant={ForceConstant}\n')
                for i, j in pairs:
                    d = atoms.get_distance(i, j)
                    outf.write(f'  distance: {i+1}, {j+1}, {d:.4f}\n')
                outf.write('$end\n')
            command += ['--cinp', 'restraints.inp']
        log = os.path.join(folder, 'crest.out')
        with open(log, 'wb') as outf:
            process = subprocess.Popen(command, cwd = folder, stdout = outf, stderr = subprocess.STDOUT,
                                       stdin = subprocess.DEVNULL, env = env,
                                       start_new_session = os.name == 'posix')
            try:
                while process.poll() is None:
                    if callback is not None:
                        callback()
                    time.sleep(0.2 if callback is None else 1)
            finally:
                _Stop(process)
        result = os.path.join(folder, 'crest_conformers.xyz')
        if process.returncode or not os.path.isfile(result):
            with open(log, encoding = 'utf-8', errors = 'replace') as inpf:
                raise CRESTError(f'CREST has failed: {_Reason(inpf.read())}')
        frames = read(result, ':', format = 'xyz')
        with open(result, encoding = 'utf-8') as inpf:
            lines = inpf.read().splitlines()
    if any(frame.get_chemical_symbols() != atoms.get_chemical_symbols() for frame in frames):
        raise CRESTError('CREST has changed the order of atoms')
    n = len(atoms) + 2

    return [frame.get_positions() for frame in frames], \
           [float(lines[k*n + 1].split()[0]) for k in range(len(frames))]


#%% Stereochemistry

def _Volume(a, b, c):
    '''Triple product of the directions of three vectors'''
    return float(np.dot(a, np.cross(b, c))
                 / (np.linalg.norm(a)*np.linalg.norm(b)*np.linalg.norm(c)))


def _Configurations(X):
    '''Tetrahedral atoms of the ligands with a configuration that the stereomer
    fixes, and three of their neighbors. A stereocenter that is left open, such as the
    nitrogen atom of a secondary amine with ``regime = 'CA'``, differs between the
    conformers of MACE as well.

    Returns:
        List[Tuple[int, List[int]]]: atoms with their neighbors
    '''
    out = []
    for atom in X.mol.GetAtoms():
        i = atom.GetIdx()
        if i == X._idx_CA or atom.GetChiralTag() not in (Chem.ChiralType.CHI_TETRAHEDRAL_CW,
                                                         Chem.ChiralType.CHI_TETRAHEDRAL_CCW):
            continue
        near = [other.GetIdx() for other in X.mol3D.GetAtomWithIdx(i).GetNeighbors()]
        if len(near) >= 3:
            out.append((i, near[:3]))
    return out


def _StereoDifference(P, Q, ca, donors, centers):
    '''Compares the configurations of the ligands and the arrangement of the
    donor atoms in two sets of coordinates'''
    for i, near in centers:
        before, after = (_Volume(*(R[k] - R[i] for k in near)) for R in (P, Q))
        if before*after < 0 and min(abs(before), abs(after)) > 0.2:
            return 'configuration of a ligand changed'
    # the metal: chirality of each three donors, and pairs in trans positions
    v0, v1 = ([(R[i] - R[ca]) / np.linalg.norm(R[i] - R[ca]) for i in donors] for R in (P, Q))
    for i in range(len(donors)):
        for j in range(i):
            angles = [np.degrees(np.arccos(np.clip(v[i] @ v[j], -1, 1))) for v in (v0, v1)]
            if min(angles) < 125 and max(angles) > 150:
                return 'arrangement of the donor atoms changed'
            for k in range(j):
                before, after = _Volume(v0[i], v0[j], v0[k]), _Volume(v1[i], v1[j], v1[k])
                if before*after < 0 and min(abs(before), abs(after)) > 0.4:
                    return 'arrangement of the donor atoms changed'
    return None


def _Exchanges(X, confId):
    '''Exchanges of equal atoms that change the places of donor atoms, e.g. of the
    two double bonds of norbornadiene

    Returns:
        Iterator[Dict[int, int]]: partner of each atom; hydrogen atoms are not included
    '''
    from ._compare import Skeleton, _DonorPairings, _Match
    S = Skeleton(X, confId)
    for pairs in _DonorPairings(S, S):
        if any(i != j for i, j in pairs.items()):
            yield from _Match(S, S.nodes, {i: k for k, i in enumerate(pairs, 1)},
                              S, S.nodes, {j: k for k, j in enumerate(pairs.values(), 1)}, MaxMatches)


def _Exchange(X, Q, pairs, centers):
    '''Coordinates with the exchanged atoms, as far as :func:`_StereoDifference` uses them'''
    out = Q.copy()
    for i, j in pairs.items():
        out[i] = Q[j]
    # a stereocenter has one hydrogen atom at most
    for i, near in centers:
        for h in set(near) - set(pairs):
            out[h] = next((Q[a.GetIdx()] for a in X.mol3D.GetAtomWithIdx(pairs[i]).GetNeighbors()
                           if a.GetIdx() not in pairs), Q[h])
    return out


def SameStereomer(X, Y, confId = 0):
    '''Checks that a conformer of Y, a copy of X, has the bonds and the
    stereochemistry of the same conformer of X. Equal donor atoms can have changed their
    places without breaking a bond, for example by a rotation of norbornadiene: this is the
    same stereomer.

    Arguments:
        X, Y (mace.Complex): reference and changed complex
        confId (int): conformer of both

    Returns:
        Optional[str]: None if it is the same stereomer, or the difference
    '''
    P, Q = (Z.mol3D.GetConformer(confId).GetPositions() for Z in (X, Y))
    ca, mol = X._idx_CA, X.mol3D
    d0, d1 = (_uma._DonorDistances(Z, confId) for Z in (X, Y))
    if any(d1[i] > 1.25*d0[i] for i in d0):
        return 'donor atom lost'
    for bond in mol.GetBonds():
        i, j = bond.GetBeginAtomIdx(), bond.GetEndAtomIdx()
        if ca in (i, j) or 0 in (mol.GetAtomWithIdx(k).GetAtomicNum() for k in (i, j)):
            continue
        if np.linalg.norm(Q[i] - Q[j]) > 1.3*np.linalg.norm(P[i] - P[j]):
            return 'bond broken'
    donors, centers = sorted(d0), _Configurations(X)
    difference = _StereoDifference(P, Q, ca, donors, centers)
    if difference and all(_StereoDifference(P, _Exchange(X, Q, pairs, centers), ca, donors, centers)
                          for pairs in _Exchanges(X, confId)):
        return difference
    try:
        if Y.GetIUPACDescriptor(confId).get('verified') is False \
           and X.GetIUPACDescriptor(confId).get('verified') is not False:
            return 'IUPAC descriptor changed'
    except Exception:
        pass

    return None


#%% Search

def SearchConformers(X, confId = 0, method = _xtb.Models[0], charge = None, multiplicity = None,
                     effort = 'normal', window = DefaultWindow, threads = None, program = 'crest',
                     fmax = Fmax, steps = 500, callback = None, calculator = None,
                     hold = True, known = ()):
    '''Finds conformers of a stereomer with CREST

    The conformer is optimized with xTB, CREST starts from it, and the structures of
    CREST are optimized with the same method. Other stereomers, duplicates and
    structures that did not converge are not returned.

    Arguments:
        X (mace.Complex): complex with conformers; it is not changed
        confId (int): conformer to start from
        method (str): "GFN2-xTB" or "GFN1-xTB"
        charge, multiplicity (Optional[int]): see
            :func:`mace._uma.OptimizeConformer`
        effort, window, threads, program, callback: see :func:`RunCREST`
        fmax, steps: see :func:`mace._uma.OptimizeConformer`
        calculator (Optional[Calculator]): ASE calculator for the
            optimization instead of the one of method
        hold (bool): keep the distances between the central atom and the donor
            atoms during the search; the optimization afterwards is free
        known (Sequence[Tuple[mace.Complex, int]]): optimized structures of
            the stereomer (complex and its conformer) that must not be found again

    Returns:
        Tuple[List[dict], dict]: results in the form of
        :func:`mace._uma.OptimizeConformer`, from the lowest energy, and the numbers of
        structures: "found" by CREST, "duplicates", "known", "not converged" and one key
        for each result of :func:`SameStereomer`
    '''
    if calculator is None:
        # before the search: tblite can be missing
        calculator, _, _ = _uma.GetCalculator(method)
    atoms, idxs = _uma.ConformerToAtoms(X, confId, charge, multiplicity)
    charge, multiplicity = atoms.info['charge'], atoms.info['spin']

    def optimize(Y):
        res = _uma.OptimizeConformer(Y, confId, calculator, charge, multiplicity, fmax, steps,
                                     task = _xtb.Task, callback = callback)
        return res, SameStereomer(X, res['complex'], confId) or (None if res['converged'] else 'not converged')

    # bonds of UFF can be 0.2 A too long
    start, problem = optimize(X)
    if problem:
        raise CRESTError(f'the starting structure is not stable with {method}: {problem}')
    atoms.set_positions(start['atoms'].get_positions())
    # without this a donor atom can leave the metal, be inverted and come back,
    # and small ligands such as hydride change their places
    number = {idx: k for k, idx in enumerate(idxs) if idx is not None}
    sphere = [number[i] for i in [X._idx_CA, *X._DAs] if i in number]
    pairs = list(combinations(sphere, 2)) if hold else []
    frames, _ = RunCREST(atoms, method, effort, window, threads, program, callback, pairs)
    counts = {'found': len(frames)}
    shape_start = _shape.ConformerShape(X, confId)
    results = [start]
    for coords in frames:
        Y = deepcopy(X)
        _uma._SetPositions(Y, confId, {idx: coords[k] for k, idx in enumerate(idxs) if idx is not None})
        res, problem = optimize(Y)
        if problem:
            counts[problem] = counts.get(problem, 0) + 1
            continue
        res['shape_start'] = shape_start
        res['shape_check'] = _shape.CompareShapes(shape_start, res['shape'])
        results.append(res)
    # duplicates
    results.sort(key = lambda res: res['E'])
    Z = JoinConformers(X, list(known) + [(res['complex'], confId) for res in results])
    compare, n = ConformerComparison(Z), len(known)
    kept, ids = [], []
    for k, res in enumerate(results, n):
        if any(compare.IsClose(j, k, Duplicate) for j in range(n)):
            counts['known'] = counts.get('known', 0) + 1
        elif any(compare.IsClose(j, k, Duplicate) for j in ids):
            counts['duplicates'] = counts.get('duplicates', 0) + 1
        else:
            ids.append(k)
            kept.append(res)

    return kept, counts
