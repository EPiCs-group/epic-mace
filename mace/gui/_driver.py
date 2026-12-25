'''Runs epic-mace jobs for the GUI without Streamlit: the same parameters,
checks and output files as the command-line tool, plus UMA optimization
of selected conformers.'''

#%% Imports

import csv
import io
import os
import warnings
import zipfile
from contextlib import redirect_stdout

from .. import __main__ as cli
from .. import _uma


#%% Job

class Job:
    '''Result of a run: the parameters, the stereomers of each system (with
    their conformers), the rows of the isomer and conformer tables, the
    printed log, the output directory and the texts of the warnings'''

    def __init__(self, params, systems, log, out_dir, warnings = ()):
        self.params = params
        self.systems = systems
        self.log = log
        self.out_dir = out_dir
        self.warnings = list(warnings)
        tables = params.get('tables') or {'isomers': [], 'conformers': []}
        self.isomers = tables['isomers']
        self.conformers = tables['conformers']
        self.uma = []

    def Conformers(self, fullname, iso):
        '''Conformer IDs of an isomer, from the lowest UFF energy'''
        X = self.systems[fullname][iso]
        ids = [c.GetId() for c in X.mol3Dx.GetConformers()] if X.GetNumConformers() else []
        return sorted(ids, key = X.GetConfEnergy)

    def Selection(self, scope, fullname = None, iso = None, confId = None):
        '''Conformers to optimize as a list of (system, isomer, conformer):
        scope "selected" (the given one), "lowest" (lowest UFF energy of
        each isomer of each system) or "all"'''
        if scope == 'selected':
            return [(fullname, iso, confId)]
        out = []
        for name, Xs in self.systems.items():
            for i in range(len(Xs)):
                ids = self.Conformers(name, i)
                out += [(name, i, c) for c in (ids[:1] if scope == 'lowest' else ids)]
        return out


def DefaultArguments(out_dir):
    '''Arguments of the command-line tool with their default values'''
    return vars(cli.get_parser().parse_args([out_dir]))


def RunJob(settings, out_dir, substituents = None):
    '''Runs epic-mace as the command-line tool does

    Arguments:
        settings (dict): command-line arguments with underscores (name,
            geom, complex or ligands and CA, regime, num_confs, ...; R1, R2,
            ... as lists of substituent names); missing ones get the
            default values of the command-line tool
        out_dir (str): output directory (must exist)
        substituents (Optional[str]): YAML text of the substituents file

    Returns:
        Job: the result

    Raises:
        mace.__main__.MaceInputError: bad input (the message is meant for
            the user)
    '''
    args = DefaultArguments(out_dir)
    args.update({k: v for k, v in settings.items() if v is not None})
    if substituents:
        path = os.path.join(out_dir, 'substituents.yaml')
        with open(path, 'w', encoding = 'utf-8') as outf:
            outf.write(substituents)
        args['substituents_file'] = path
    log = io.StringIO()
    with redirect_stdout(log), warnings.catch_warnings(record = True) as caught:
        warnings.simplefilter('always', UserWarning)
        params = cli.check_arguments(args)
        systems = cli.run_jobs(params)
    messages = list(dict.fromkeys(str(w.message) for w in caught
                                  if issubclass(w.category, UserWarning)))

    return Job(params, systems, log.getvalue(), out_dir, messages)


#%% UMA

_UMAColumns = ['name', 'iso', 'conf', 'iupac', 'E_UMA_eV', 'dE_kcal', 'converged',
               'steps', 'fmax', 'rmsd', 'charge', 'multiplicity', 'lost_donors',
               'iupac_verified', 'shape_start', 'cshm_start', 'shape', 'cshm',
               'shape_check', 'model', 'file']


def OptimizeSelection(job, selection, progress = None, charge = None,
                      multiplicity = None, **kwargs):
    '''Optimizes conformers of a job with UMA; writes
    uma/<system>_iso<i>_conf<c>_uma.xyz and uma/<job name>_uma.csv in the
    output directory and adds the results to job.uma

    Arguments:
        job (Job): the job
        selection (List[Tuple[str, int, int]]): (system, isomer, conformer)
        progress (Optional[Callable[[int, int, str], None]]): called before
            each optimization with (index, total, label)
        charge, multiplicity (Optional[int]): for all conformers; by default
            from the formal charges and the electron count of each complex
        kwargs: other arguments of :func:`mace._uma.OptimizeConformer`

    Returns:
        List[dict]: the results (see :func:`mace._uma.OptimizeConformer`)
            with "name", "iso", "file"
    '''
    out_dir = os.path.join(job.out_dir, 'uma')
    os.makedirs(out_dir, exist_ok = True)
    results = []
    for k, (name, iso, confId) in enumerate(selection):
        label = f'{name} iso{iso} conf{confId}'
        if progress:
            progress(k, len(selection), label)
        X = job.systems[name][iso]
        res = _uma.OptimizeConformer(X, confId, charge = charge,
                                     multiplicity = multiplicity, **kwargs)
        res['name'], res['iso'] = name, iso
        res['file'] = f'uma/{name}_iso{iso}_conf{confId}_uma.xyz'
        with open(os.path.join(job.out_dir, res['file']), 'w', encoding = 'utf-8') as outf:
            outf.write(res['xyz'])
        results.append(res)
    if progress:
        progress(len(selection), len(selection), 'done')
    # replace earlier results of the same conformers
    keys = {(r['name'], r['iso'], r['confId']) for r in results}
    job.uma = [r for r in job.uma if (r['name'], r['iso'], r['confId']) not in keys] + results
    WriteUMATable(job)

    return results


def _ShapeValue(shape, key):
    '''Value for the table; None if there are no reference shapes'''
    if not shape:
        return None
    return round(shape[key], 2) if key == 'cshm' else shape[key]


def UMARows(job):
    '''Rows of the UMA table; dE is relative to the lowest UMA energy of
    the same system (the same molecule with the same charge and
    multiplicity)'''
    best = {}
    for r in job.uma:
        key = (r['name'], r['charge'], r['multiplicity'])
        best[key] = min(best.get(key, r['E']), r['E'])
    rows = []
    for r in sorted(job.uma, key = lambda r: (r['name'], r['E'])):
        key = (r['name'], r['charge'], r['multiplicity'])
        rows.append({'name': r['name'], 'iso': r['iso'], 'conf': r['confId'],
                     'iupac': r['iupac'], 'E_UMA_eV': round(r['E'], 6),
                     'dE_kcal': round((r['E'] - best[key]) * _uma.EV_TO_KCAL, 2),
                     'converged': r['converged'], 'steps': r['steps'],
                     'fmax': round(r['fmax'], 4), 'rmsd': round(r['rmsd'], 3),
                     'charge': r['charge'], 'multiplicity': r['multiplicity'],
                     'lost_donors': ';'.join(str(n) for n in r['lost_donors']),
                     'iupac_verified': r['iupac_verified'],
                     'shape_start': _ShapeValue(r['shape_start'], 'shape'),
                     'cshm_start': _ShapeValue(r['shape_start'], 'cshm'),
                     'shape': _ShapeValue(r['shape'], 'shape'),
                     'cshm': _ShapeValue(r['shape'], 'cshm'),
                     'shape_check': r['shape_check'], 'model': r['model'],
                     'file': r['file']})
    return rows


def WriteUMATable(job):
    '''Writes uma/<job name>_uma.csv'''
    path = os.path.join(job.out_dir, 'uma', f'{job.params["name"]}_uma.csv')
    os.makedirs(os.path.dirname(path), exist_ok = True)
    with open(path, 'w', newline = '', encoding = 'utf-8') as outf:
        writer = csv.DictWriter(outf, fieldnames = _UMAColumns)
        writer.writeheader()
        writer.writerows(UMARows(job))
    return path


#%% Files

def ZipDirectory(path):
    '''Contents of a directory as zip archive (bytes)'''
    buffer = io.BytesIO()
    with zipfile.ZipFile(buffer, 'w', zipfile.ZIP_DEFLATED) as zf:
        for root, _, files in os.walk(path):
            for name in sorted(files):
                full = os.path.join(root, name)
                zf.write(full, os.path.relpath(full, path))
    return buffer.getvalue()
