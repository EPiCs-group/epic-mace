'''Import of xyz-files made by MACE into a campaign database
(:mod:`mace._db`): the structures of ``epic-mace`` and the results of the
optimizations with :func:`mace._uma.OptimizeConformer`, which are recognised
by the key "uma" or "xtb" of the comment line.
'''

#%% Imports

import json
import os
import re
import uuid

import mace

from . import _db, _shape, _uma, _xtb
from ._complex_init_files import _ComplexFromXYZText, _ReadXYZ
from ._smiles_parsing import MolToSmiles


#%% Constants

# <name>_iso<i>[_<descriptor>][_conf<c>][_<method>]
_FileName = re.compile(r'^(?P<name>.+)_iso(?P<iso>\d+)(?=_|$)(?:.*?_conf(?P<conf>\d+)(?=_|$))?')


#%% Files

def _Frames(text):
    '''Splits the text of an xyz-file

    Returns:
        List[Tuple[str, dict]]: text and the comment line of each structure;
        empty if the file was not made by MACE
    '''
    lines = text.splitlines()
    frames, k = [], 0
    while k < len(lines) and lines[k].strip():
        try:
            n = int(lines[k])
            info = json.loads(lines[k+1])
        except (ValueError, IndexError):
            return []
        if not isinstance(info, dict) or 'smiles3Dx' not in info:
            return []
        frames.append(('\n'.join(lines[k:k+n+2]) + '\n', info))
        k += n + 2
    return frames


def FindFiles(folder):
    '''Finds the xyz-files of MACE in a folder and its subfolders

    Arguments:
        folder (str): path of the folder

    Returns:
        Tuple[dict, dict, List[Tuple[str, str]]]: files with generated
        structures ({name: {iso: (path, text)}}), optimized structures
        ({name: [(iso, conf, path, text, info)]}), and the files that were
        left out with the reasons
    '''
    if not os.path.isdir(folder):
        raise ValueError(f'the folder does not exist: {folder}')
    generated, optimized, left_out = {}, {}, []
    for where, folders, files in os.walk(folder):
        folders.sort()
        for file in sorted(files):
            if not file.lower().endswith('.xyz'):
                continue
            path = os.path.join(where, file)
            try:
                text = _ReadXYZ(path)
            except (OSError, UnicodeDecodeError) as e:
                left_out.append((path, f'cannot be read: {e}'))
                continue
            frames = _Frames(text)
            if not frames:
                left_out.append((path, 'not made by MACE'))
                continue
            found = _FileName.match(os.path.splitext(file)[0])
            if not found:
                left_out.append((path, 'the name of the file has no number of the stereomer (_iso0)'))
                continue
            name, iso, conf = found['name'], int(found['iso']), found['conf']
            if any('uma' in info or 'xtb' in info for _, info in frames):
                for k, (block, info) in enumerate(frames):
                    if 'uma' in info or 'xtb' in info:
                        number = int(conf) if conf is not None and len(frames) == 1 else k
                        optimized.setdefault(name, []).append((iso, number, path, block, info))
                continue
            known = generated.setdefault(name, {})
            if iso in known:
                left_out.append((path, f'the same stereomer as {known[iso][0]}'))
            else:
                known[iso] = (path, ''.join(block for block, _ in frames))
    return generated, optimized, left_out


#%% Rows

def _IsomerRow(name, iso, X):
    '''Row of the table of isomers; what the program cannot find out again
    (the T-REX string without the package trex) is taken from the file'''
    stereo = X.GetStereoInfo()
    row = {'name': name, 'iso': iso, 'rule_flags': '', 'n_confs': X.GetNumConformers(),
           'E_min': None, 'E_rel': None, 'failure': '', 'file': '',
           'equivalent_codes': ';'.join(stereo.get('equivalent_codes') or [])}
    row.update({key: stereo.get(key) for key in ('family_code', 'mirror_code', 'chiral', 'mirror_dropped')})
    row.update(X._GetIUPACSummary())
    row.update(X._GetTREXSummary())
    trex = ((getattr(X, '_imported_meta', None) or {}).get('meta') or {}).get('trex')
    if not row.get('trex') and trex:
        row.update(trex = trex.get('string'), trex_status = trex.get('status'), trex_reason = trex.get('reason'))
    return row


def _ReadGenerated(name, files):
    '''Stereomers of a complex and what :func:`mace._db.WriteSystem` needs
    for them'''
    isos = sorted(files)
    Xs = []
    for iso in isos:
        path, text = files[iso]
        try:
            Xs.append(_ComplexFromXYZText(text))
        except ValueError as e:
            raise ValueError(f'{path}: {e}')
        if getattr(Xs[-1], '_imported_meta', None) is None:
            Xs[-1].numbering = 'legacy'
    rows = [_IsomerRow(name, iso, X) for iso, X in zip(isos, Xs)]
    Es = [min(X.GetConfEnergy(k) for k in range(X.GetNumConformers())) for X in Xs]
    for row, E in zip(rows, Es):
        row.update(E_min = f'{E:.2f}', E_rel = f'{E - min(Es):.2f}')
    return isos, Xs, rows


def _Method(info):
    '''Results of the optimization, model and task'''
    res = info.get('uma') or info.get('xtb')
    return res, _xtb.ModelName(res['model']) or res['model'], res.get('task')


def _FindStart(starts, number, info):
    '''Generated structure from which the optimization started. Its number in
    the name of the file is its place in the file of generated structures; the
    UFF energy, which an optimized structure keeps, has to be the same.'''
    same = [row for row in starts if abs(row.E_UFF - float(info['E'])) < 0.006]
    for row in same:
        if row.conf == number:
            return row
    return same[0] if len(same) == 1 else None


def _OptimizedRow(start, text, info, fmax):
    '''Atoms, keys and data of an optimized structure'''
    from ase.calculators.singlepoint import SinglePointCalculator
    res, model, task = _Method(info)
    X = _ComplexFromXYZText(text)
    atoms, _ = _uma.ConformerToAtoms(X, 0, res['charge'], res['multiplicity'])
    if list(atoms.numbers) != list(start.numbers):
        raise ValueError('its atoms are not those of the generated structure')
    initial = start.toatoms()
    initial.calc = None
    initial.set_positions(atoms.get_positions())
    _db._SetTotalCharge(initial, int(res['charge']))
    initial.calc = SinglePointCalculator(initial, energy = float(res['E_eV']))
    initial.calc.name = model
    lost = list(res.get('lost_donors') or [])
    number = {idx: n for n, idx in enumerate(X._GetExportOrder())}
    shape_start = _shape.ConformerShape(_db.ComplexFromRow(start), start.conf)
    shape = _shape.ConformerShape(X, 0, [i for i in X._DAs if number[i] not in lost])
    keys = {key: start.get(key) for key in ('name', 'iso', 'conf', 'geom', 'iupac', 'skew_line', 'ligand_stereo',
                                            'trex', 'family_code', 'chiral', 'E_UFF', 'dE_UFF')}
    keys.update(_db._ResultKeys({
        'E_start': res.get('E_start_eV'), 'converged': bool(res['converged']), 'steps': res.get('steps'),
        'rmsd': res['rmsd'], 'lost_donors': lost, 'iupac_verified': res.get('iupac_verified'),
        'shape_start': shape_start, 'shape': shape,
        'shape_check': 'donor lost' if lost else _shape.CompareShapes(shape_start, shape)}))
    keys.update(kind = 'optimized', start_id = start.id, claim = 'import-' + uuid.uuid4().hex, model = model,
                task = task, fmax_target = float(fmax), total_charge = int(res['charge']),
                multiplicity = int(res['multiplicity']), status = 'done')
    data = {'xyz': text, 'lost_donors': lost, 'shape_start': shape_start, 'shape': shape,
            'mace_version': mace.__version__}
    return initial, _db._KeyValues(keys), data


#%% Import

def ImportFolder(path, folder, fmax = 0.05, progress = None):
    '''Adds the xyz-files of MACE in a folder to a database. The files are not
    changed. What is in the database already is skipped, so the import can be
    repeated when there are new results.

    Arguments:
        path (str): path of the database; it is made if it does not exist
        folder (str): folder with the files, also in subfolders
        fmax (float): threshold of the forces that the optimizations had,
            eV/A. The files do not have it; :func:`mace._db.OptimizeDatabase`
            uses it to recognise what is done
        progress (Optional[Callable[[str], None]]): gets a line of text for
            each complex and for each file with a problem

    Returns:
        dict: numbers of "complexes", "stereomers", "conformers" and
        "optimized" structures added, and of "skipped" structures and
        files "left out"
    '''
    _db.CheckPath(path)
    say = progress or (lambda text: None)
    generated, optimized, left_out = FindFiles(folder)
    counts = {key: 0 for key in ('complexes', 'stereomers', 'conformers', 'optimized', 'skipped')}
    for name in sorted(set(generated) | set(optimized)):
        results = optimized.get(name, [])
        try:
            if name not in generated:
                raise ValueError('there are optimized structures only; the files with the generated ones '
                                 f'({name}_iso0.xyz ...) are needed too')
            isos, Xs, rows = _ReadGenerated(name, generated[name])
            multiplicities = {_Method(info)[0]['multiplicity'] for *_, info in results}
            settings = {'geom': Xs[0].geom, 'imported': True,
                        'multiplicity': multiplicities.pop() if len(multiplicities) == 1 else None,
                        'smiles': ' '.join(f'{iso}:{MolToSmiles(X.mol)}' for iso, X in zip(isos, Xs))}
            # the multiplicity of the generated structures is a guess until there are results
            same = {key: val for key, val in settings.items() if key != 'multiplicity'}
            if _db.HasSystem(path, name, same):
                counts['skipped'] += sum(X.GetNumConformers() for X in Xs)
                state = 'the generated structures are in the database already'
            else:
                confs = [list(range(X.GetNumConformers())) for X in Xs]
                _db.WriteSystem(path, name, Xs, rows, confs, settings, isos)
                counts['complexes'] += 1
                counts['stereomers'] += len(Xs)
                counts['conformers'] += sum(map(len, confs))
                state = f'{len(Xs)} stereomers, {sum(map(len, confs))} generated structures'
        except ValueError as e:
            files = [file for file, _ in generated.get(name, {}).values()] + [item[2] for item in results]
            left_out += [(file, None) for file in dict.fromkeys(files)]
            say(f'{name}: left out: {e}')
            continue
        db = _db.Connect(path)
        starts = {}
        for row in db.select(kind = 'conformer', name = name):
            starts.setdefault(row.iso, []).append(row)
        done = {(row.start_id, row.model, row.task, row.total_charge, row.multiplicity)
                for row in db.select(kind = 'optimized', name = name, status = 'done', include_data = False)
                if row.get('start_id')}
        new = []
        for iso, number, file, text, info in results:
            try:
                start = _FindStart(starts.get(iso, []), number, info)
                if start is None:
                    raise ValueError('the generated structure from which it started is not found')
                res, model, task = _Method(info)
                key = (start.id, model, task, res['charge'], res['multiplicity'])
                if key in done:
                    counts['skipped'] += 1
                    continue
                new.append(_OptimizedRow(start, text, info, fmax))
                done.add(key)
            except (ValueError, KeyError) as e:
                left_out.append((file, f'missing key {e}' if isinstance(e, KeyError) else str(e)))
        if new:
            with _db._Transaction(db):
                for atoms, keys, data in new:
                    db.write(atoms, keys, data = data)
        counts['optimized'] += len(new)
        say(f'{name}: {state}, {len(new)} optimized structures added')
    for file, reason in left_out:
        if reason:
            say(f'left out: {file}: {reason}')
    counts['left out'] = len({file for file, _ in left_out})

    return counts
