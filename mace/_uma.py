'''Geometry optimization of the generated conformers with UMA, the
machine-learned interatomic potential of Meta FAIR Chemistry (package
``fairchem-core``).

The optional packages are imported on first use only: ``ase`` for the
optimizers and ``fairchem-core`` (with ``torch``) for the model. The UMA
weights are distributed on Hugging Face (repository ``facebook/UMA``) after
the licence is accepted there; the token of that account is read from the
``HF_TOKEN`` environment variable or from ``hf auth login``.

UMA reads the total charge and the spin multiplicity of the molecule
(``task='omol'``). They are not known to MACE in general: the charge is
taken from the formal charges of the SMILES, and the multiplicity defaults
to the lowest one compatible with the number of electrons (1 or 2). For
open-shell metal centres it has to be given.
'''

#%% Imports

import json
from copy import deepcopy

import numpy as np

from . import _shape, _xtb


#%% Constants

DefaultModel = 'uma-s-1p2p1'
DefaultTask = 'omol'
EV_TO_KCAL = 23.060547830619  # kcal/mol per eV

_Calculators = {}


class UMAError(Exception):
    '''UMA cannot be used: a package is missing, or the model cannot be
    downloaded'''


#%% Availability and the calculator

def Available():
    '''Checks whether the packages needed for UMA optimization are installed

    Returns:
        Tuple[bool, str]: availability and, if not available, what is missing
    '''
    missing = []
    try:
        import ase  # noqa: F401
    except ImportError:
        missing.append('ase')
    try:
        import fairchem.core  # noqa: F401
    except ImportError:
        missing.append('fairchem-core')
    if missing:
        return False, 'not installed: ' + ', '.join(missing) + \
                      ' (pip install "epic-mace[uma]")'
    return True, ''


def AvailableModels():
    '''Names of the pretrained models known to the installed fairchem-core;
    an empty list if it is not installed'''
    try:
        from fairchem.core.calculate import pretrained_mlip
    except ImportError:
        return []
    return [name for name in pretrained_mlip.available_models if name.startswith('uma')]


def _DefaultDevice():
    try:
        import torch
        return 'cuda' if torch.cuda.is_available() else 'cpu'
    except ImportError:
        return 'cpu'


def _AccessMessage(model, error):
    return (f'The UMA model "{model}" cannot be loaded: {type(error).__name__}: {error}\n'
            'The UMA weights are gated on Hugging Face: log in at '
            'https://huggingface.co, accept the licence at '
            'https://huggingface.co/facebook/UMA, create an access token '
            '(read) and either run "hf auth login" or set the HF_TOKEN '
            'environment variable before starting epic-mace. The machine '
            'needs access to huggingface.co for the first download (the '
            'weights are cached in ~/.cache/fairchem afterwards).')


def GetUMACalculator(model = DefaultModel, device = None, task = DefaultTask,
                     inferenceSettings = 'single_point'):
    '''Returns an ASE calculator of a UMA model; calculators are cached for
    the process, so the model is loaded once

    Arguments:
        model (str): name of a pretrained model (see :func:`AvailableModels`)
            or path to a checkpoint file
        device (Optional[str]): "cpu" or "cuda"; by default "cuda" if
            available
        task (str): UMA task; "omol" (molecules, uses charge and spin) is
            the one for metal complexes
        inferenceSettings (str): fairchem inference mode

    Returns:
        ase.calculators.calculator.Calculator: the calculator
    '''
    ok, msg = Available()
    if not ok:
        raise UMAError('UMA optimization is ' + msg)
    device = device or _DefaultDevice()
    key = (model, device, task, inferenceSettings)
    if key in _Calculators:
        return _Calculators[key]
    from fairchem.core import pretrained_mlip, FAIRChemCalculator
    try:
        try:
            predictor = pretrained_mlip.get_predict_unit(
                model, inference_settings = inferenceSettings, device = device)
        except TypeError:
            # fairchem-core releases before inference_settings
            predictor = pretrained_mlip.get_predict_unit(model, device = device)
    except Exception as e:
        if isinstance(e, (KeyError, ValueError)) and 'not found' in str(e).lower():
            raise UMAError(f'Unknown UMA model "{model}"; known models: '
                           f'{", ".join(AvailableModels())}') from e
        # gated repository, missing token, no network access to huggingface.co
        raise UMAError(_AccessMessage(model, e)) from e
    calc = FAIRChemCalculator(predictor, task_name = task)
    _Calculators[key] = calc

    return calc


def GetCalculator(model = DefaultModel, device = None, task = DefaultTask):
    '''Calculator of a UMA model or of an xTB method, by its name

    Arguments:
        model (str): "GFN2-xTB", "GFN1-xTB" or a UMA model
        device, task: for UMA, see :func:`GetUMACalculator`

    Returns:
        Tuple[Calculator, str, str]: the ASE calculator, and the names of the
        model and of the task for the results
    '''
    name = _xtb.ModelName(model)
    if name:
        return _xtb.GetXTBCalculator(name), name, _xtb.Task
    return GetUMACalculator(model, device, task), model, task


#%% Charge and multiplicity

def TotalCharge(X):
    '''Total charge of the complex: the sum of the formal charges'''
    return int(sum(a.GetFormalCharge() for a in X.mol.GetAtoms()))


def DefaultMultiplicity(X, charge = None):
    '''Lowest spin multiplicity compatible with the number of electrons
    (1 for an even number, 2 for an odd one). This is a guess: high-spin
    states of 3d metals need the multiplicity given explicitly.'''
    if charge is None:
        charge = TotalCharge(X)
    confId = X.mol3Dx.GetConformers()[0].GetId() if X.GetNumConformers() else None
    if confId is not None:
        symbols, _ = X.GetOutputAtoms(confId)
        Z = sum(_AtomicNumber(s) for s in symbols if s != 'X')
    else:
        Z = sum(a.GetAtomicNum() + a.GetTotalNumHs() for a in X.mol.GetAtoms())
    return 1 if (Z - charge) % 2 == 0 else 2


def _AtomicNumber(symbol):
    from rdkit import Chem
    return Chem.GetPeriodicTable().GetAtomicNumber(symbol)


#%% Conformer <-> ASE

def ConformerToAtoms(X, confId = 0, charge = None, multiplicity = None):
    '''Converts a conformer to ase.Atoms in the order of the xyz output,
    without the centroids of haptic ligands (dummy atoms "X")

    Arguments:
        X (mace.Complex): complex with conformers
        confId (int): conformer
        charge (Optional[int]): total charge; formal charges by default
        multiplicity (Optional[int]): spin multiplicity; see
            :func:`DefaultMultiplicity`

    Returns:
        Tuple[ase.Atoms, List[Optional[int]]]: atoms (charge and spin in
        atoms.info) and, for each of them, the index of the atom of
        X.mol3D (None for hydrogens added to Cp and arene rings on export)
    '''
    from ase import Atoms
    symbols, coords = X.GetOutputAtoms(confId)
    order = X._GetExportOrder()[:X.mol3D.GetNumAtoms()]
    idxs = list(order) + [None] * (len(symbols) - len(order))
    keep = [i for i, s in enumerate(symbols) if s != 'X']
    atoms = Atoms([symbols[i] for i in keep], positions = coords[keep])
    if charge is None:
        charge = TotalCharge(X)
    if multiplicity is None:
        multiplicity = DefaultMultiplicity(X, charge)
    atoms.info['charge'] = int(charge)
    atoms.info['spin'] = int(multiplicity)

    return atoms, [idxs[i] for i in keep]


def _Kabsch(P, Q):
    '''Rotation R and translation t with R @ p + t ~ q (least squares)'''
    p0, q0 = P.mean(axis = 0), Q.mean(axis = 0)
    H = (P - p0).T @ (Q - q0)
    U, S, Vt = np.linalg.svd(H)
    d = np.sign(np.linalg.det(Vt.T @ U.T))
    D = np.diag([1.0, 1.0, d])
    R = Vt.T @ D @ U.T
    return R, q0 - R @ p0


def _RMSD(P, Q):
    '''RMSD after the best superposition'''
    R, t = _Kabsch(P, Q)
    return float(np.sqrt(((P @ R.T + t - Q) ** 2).sum(axis = 1).mean()))


def _SetPositions(X, confId, positions):
    '''Writes new positions of the atoms of X.mol3D (dict idx -> xyz) into
    the conformer of mol, mol3D and mol3Dx; centroids of haptic ligands are
    placed at the centres of their coordinated atoms, the other dummy atoms
    of mol3Dx are moved with the best rigid superposition of the real atoms'''
    from rdkit.Geometry import Point3D
    conf3Dx = X.mol3Dx.GetConformer(confId)
    old = np.array([list(conf3Dx.GetAtomPosition(i)) for i in positions])
    new = np.array([positions[i] for i in positions])
    R, t = _Kabsch(old, new)
    full = {}
    for i in range(X.mol3Dx.GetNumAtoms()):
        if i in positions:
            full[i] = np.asarray(positions[i], dtype = float)
        else:
            full[i] = R @ np.array(list(conf3Dx.GetAtomPosition(i))) + t
    for c, atoms in X._haptic_DAs.items():
        if atoms and all(i in positions for i in atoms):
            full[c] = np.mean([full[i] for i in atoms], axis = 0)
    for mol in (X.mol3Dx, X.mol3D, X.mol):
        conf = mol.GetConformer(confId)
        for i in range(mol.GetNumAtoms()):
            p = full[i]
            conf.SetAtomPosition(i, Point3D(float(p[0]), float(p[1]), float(p[2])))

    return


def _DonorDistances(X, confId):
    '''Distances from the central atom to the donor atoms, A'''
    conf = X.mol3Dx.GetConformer(confId)
    ca = np.array(list(conf.GetAtomPosition(X._idx_CA)))
    return {i: float(np.linalg.norm(np.array(list(conf.GetAtomPosition(i))) - ca))
            for i in X._DAs}


#%% Optimization

def OptimizeConformer(X, confId = 0, calculator = None, charge = None,
                      multiplicity = None, fmax = 0.05, steps = 500,
                      optimizer = 'BFGS', model = DefaultModel, device = None,
                      task = DefaultTask, maxDonorStretch = 1.25,
                      logfile = None, trajectory = None, callback = None):
    '''Optimizes a conformer with UMA, GFN2-xTB or any other ASE calculator

    The complex X is not changed: the optimized geometry is written into
    a copy, which keeps the other conformers.

    Arguments:
        X (mace.Complex): complex with conformers
        confId (int): conformer to optimize
        calculator (Optional[Calculator]): ASE calculator; by default the
            one of model, device and task (:func:`GetCalculator`)
        charge (Optional[int]): total charge; formal charges by default
        multiplicity (Optional[int]): spin multiplicity; see
            :func:`DefaultMultiplicity`
        model (str): UMA model, "GFN2-xTB" or "GFN1-xTB"
        device, task: for UMA, see :func:`GetUMACalculator`
        fmax (float): convergence threshold of the forces, eV/A
        steps (int): maximal number of optimization steps
        optimizer (str): "BFGS", "LBFGS", "FIRE" or "BFGSLineSearch"
        maxDonorStretch (float): a central atom - donor distance that
            grows by more than this factor is reported as a lost donor
        logfile (Optional[str]): log of the ASE optimizer ("-" for stdout)
        trajectory (Optional[str]): ASE trajectory file
        callback (Optional[Callable[[], None]]): called at every step of the
            optimizer; an exception raised by it stops the optimization

    Returns:
        dict: "complex" (the copy with the optimized conformer), "confId",
        "E_start" and "E" (eV), "converged", "steps", "fmax" (largest
        final force, eV/A), "rmsd" (A, after superposition), "charge",
        "multiplicity", "lost_donors" (output numbers of donor atoms that
        moved away from the central atom), "iupac" (descriptor),
        "iupac_verified" (the descriptor of the optimized geometry is the
        same), "shape_start" and "shape" (nearest ideal polyhedron before
        and after the optimization, without the lost donors; see
        :func:`mace._shape.Describe`), "shape_check" ("kept", "changed",
        "boundary", "irregular" or "donor lost"; see
        :func:`mace._shape.CompareShapes`), "model" and "task" (names of
        the model and of its task), "atoms" (ase.Atoms of the optimized
        structure with its energy and forces, without the centroids of
        haptic ligands), "xyz" (xyz block with the results in the comment line)
    '''
    import ase.optimize
    from ase.calculators.singlepoint import SinglePointCalculator
    opt_class = getattr(ase.optimize, optimizer, None)
    if opt_class is None:
        raise ValueError(f'Unknown ASE optimizer: {optimizer}')
    if confId not in [c.GetId() for c in X.mol3Dx.GetConformers()]:
        raise ValueError(f'Bad conformer ID: {confId}')
    atoms, idxs = ConformerToAtoms(X, confId, charge, multiplicity)
    model_name = model
    if calculator is None:
        calculator, model_name, task = GetCalculator(model, device, task)
    else:
        model_name = getattr(calculator, 'name', type(calculator).__name__)
    atoms.calc = calculator
    start = atoms.get_positions().copy()
    E_start = float(atoms.get_potential_energy())
    opt = opt_class(atoms, logfile = logfile, trajectory = trajectory)
    if callback is not None:
        opt.attach(callback, interval = 1)
    converged = bool(opt.run(fmax = fmax, steps = steps))
    E = float(atoms.get_potential_energy())
    forces = atoms.get_forces()
    final = atoms.get_positions()
    # write back into a copy
    Y = deepcopy(X)
    d0 = _DonorDistances(Y, confId)
    _SetPositions(Y, confId, {idx: final[k] for k, idx in enumerate(idxs) if idx is not None})
    d1 = _DonorDistances(Y, confId)
    number = {idx: n for n, idx in enumerate(Y._GetExportOrder())}
    lost = [i for i in d0 if d1[i] > maxDonorStretch * d0[i]]
    shape_start = _shape.ConformerShape(X, confId)
    shape = _shape.ConformerShape(Y, confId, [i for i in Y._DAs if i not in lost])
    lost = sorted(number[i] for i in lost)
    for mol in (Y.mol3Dx, Y.mol3D, Y.mol):
        conf = mol.GetConformer(confId)
        conf.SetDoubleProp('E_UMA', E)
        conf.SetIntProp('UMAConverged', int(converged))
    try:
        iupac = Y.GetIUPACDescriptor(confId)
        descriptor, verified = iupac.get('text'), iupac.get('verified')
    except Exception:
        descriptor, verified = None, None
    out = {'complex': Y, 'confId': confId, 'E_start': E_start, 'E': E,
           'converged': converged, 'steps': int(opt.get_number_of_steps()),
           'fmax': float(np.sqrt((forces ** 2).sum(axis = 1)).max()),
           'rmsd': _RMSD(start, final),
           'charge': atoms.info['charge'], 'multiplicity': atoms.info['spin'],
           'lost_donors': lost, 'iupac': descriptor, 'iupac_verified': verified,
           'shape_start': shape_start, 'shape': shape,
           'shape_check': 'donor lost' if lost else _shape.CompareShapes(shape_start, shape),
           'model': model_name, 'task': task}
    out['atoms'] = atoms.copy()
    out['atoms'].calc = SinglePointCalculator(out['atoms'], energy = E, forces = forces)
    out['xyz'] = _XYZWithUMA(Y, confId, out)

    return out


def _ShapeSummary(shape):
    '''Measures of a polyhedron for the output, the nearest shape first'''
    return {name: round(val, 2) for name, val in shape['measures'].items()} if shape else None


def _XYZWithUMA(Y, confId, res):
    '''xyz block of the optimized conformer; the comment line gets the key
    "uma", or "xtb" for an xTB method (energy in eV and kcal/mol and the
    settings). "E" stays the UFF energy of the starting structure.'''
    lines = Y.ToXYZBlock(confId).splitlines()
    info = json.loads(lines[1])
    # a complex read from a file writes the description of that file, which
    # belongs to the starting structure
    if 'iupac' in info:
        try:
            info['iupac'] = Y.GetIUPACDescriptor(confId)
        except Exception:
            pass
    info['xtb' if _xtb.ModelName(res['model']) else 'uma'] = {
                   'model': res['model'], 'task': res['task'],
                   'E_eV': round(res['E'], 6),
                   'E_kcal': round(res['E'] * EV_TO_KCAL, 3),
                   'charge': res['charge'], 'multiplicity': res['multiplicity'],
                   'converged': res['converged'], 'steps': res['steps'],
                   'fmax': round(res['fmax'], 4), 'rmsd': round(res['rmsd'], 4),
                   'lost_donors': res['lost_donors'],
                   'iupac_verified': res['iupac_verified'],
                   'shape_start': _ShapeSummary(res['shape_start']),
                   'shape': _ShapeSummary(res['shape']),
                   'shape_check': res['shape_check']}
    lines[1] = json.dumps(info)

    return '\n'.join(lines) + '\n'
