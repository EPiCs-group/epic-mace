'''Command-line tool for campaigns in an ASE database'''

#%% Imports

import argparse
import signal
import sys

import mace
from mace import _crest, _db, _filter, _import, _uma, _xtb


#%% Arguments

def _Share(text):
    '''Number of conformers ("10") or their share ("33%")'''
    try:
        value = float(text[:-1])/100 if text.endswith('%') else int(text)
    except ValueError:
        value = 0
    if value <= 0 or isinstance(value, float) and value > 1:
        raise argparse.ArgumentTypeError(f'"{text}" is neither a positive number nor a share such as 33%')
    return value


def get_parser():
    '''Generates CLI parser'''
    parser = argparse.ArgumentParser(
        prog = 'epic-mace-db',
        description = f'epic-mace v. {mace.__version__}. Optimizes and exports the structures '
                      'of a database made with "epic-mace --db campaign.db". To view and to '
                      'search it, use the "ase db" command of ASE.')
    commands = parser.add_subparsers(dest = 'command', metavar = 'command')
    commands.required = True
    select_help = 'selection in the syntax of "ase db", e.g. "name=Co_Me,iso<2"'
    # optimize
    opt = commands.add_parser(
        'optimize', help = 'geometry optimization with UMA or GFN2-xTB',
        description = 'Optimizes the conformers with UMA or GFN2-xTB and adds the results as new rows. '
                      'Conformers that have a result for the same settings are skipped: run '
                      'the same command again to continue an interrupted run, or in several '
                      'jobs at once to share the work.')
    opt.add_argument('db', help = 'database')
    opt.add_argument('--select', help = select_help)
    opt.add_argument('--lowest', type = int, metavar = 'N',
                     help = 'only N conformers of each stereomer, from the lowest energy of UFF or of the '
                            'model of --from. For a quick look: UFF and xTB often rank the best '
                            'conformers of DFT high')
    opt.add_argument('--from', dest = 'source', metavar = 'MODEL',
                     help = 'start from the structures optimized with this model, including those '
                            'found by CREST, instead of the generated ones')
    opt.add_argument('--model', default = _uma.DefaultModel,
                     help = 'UMA model or checkpoint file, GFN2-xTB or GFN1-xTB (default: %(default)s)')
    opt.add_argument('--device', choices = ['cpu', 'cuda'], help = 'for UMA; default: cuda if available')
    opt.add_argument('--charge', type = int,
                     help = 'total charge; default: the key total_charge of each row')
    opt.add_argument('--multiplicity', type = int,
                     help = 'spin multiplicity; default: the key multiplicity of each row')
    opt.add_argument('--fmax', type = float, default = 0.05,
                     help = 'convergence threshold of the forces, eV/A (default: %(default)s)')
    opt.add_argument('--steps', type = int, default = 500,
                     help = 'maximal number of steps (default: %(default)s)')
    opt.add_argument('--optimizer', default = 'BFGS',
                     choices = ['BFGS', 'LBFGS', 'FIRE', 'BFGSLineSearch'],
                     help = 'ASE optimizer (default: %(default)s)')
    opt.add_argument('--retry', action = 'store_true',
                     help = 'repeat optimizations that failed or did not converge')
    opt.add_argument('--stale-after', type = float, default = _db.StaleAfter/60, metavar = 'MIN',
                     help = 'take over an optimization without a sign of life for so many '
                            'minutes: its process was killed (default: %(default)g)')
    # crest
    crest = commands.add_parser(
        'crest', help = 'search for more conformers with CREST',
        description = 'Searches for more conformers of each stereomer with the program CREST, which has to '
                      'be installed (conda install -c conda-forge crest; not for Windows). The search '
                      'starts from the lowest structure optimized with the same xTB method, if there is '
                      'one, or from the lowest generated one. It can take hours for one stereomer: '
                      'select them. New conformers are added as optimized structures. Stereomers '
                      'that have a search with the same settings are skipped.')
    crest.add_argument('db', help = 'database')
    crest.add_argument('--select', help = select_help)
    crest.add_argument('--model', default = _xtb.Models[0], help = 'GFN2-xTB or GFN1-xTB (default: %(default)s)')
    crest.add_argument('--effort', default = 'normal', choices = list(_crest.Efforts),
                       help = 'from the longest search to the shortest one: normal, quick, squick, mquick '
                              '(default: %(default)s)')
    crest.add_argument('--ewin', type = float, default = _crest.DefaultWindow, metavar = 'KCAL',
                       help = 'highest relative energy of a conformer with the xTB method, kcal/mol (default: '
                            '%(default)g). A higher value loses fewer conformers that are low with DFT')
    crest.add_argument('--charge', type = int,
                       help = 'total charge; default: the key total_charge of each row')
    crest.add_argument('--multiplicity', type = int,
                       help = 'spin multiplicity; default: the key multiplicity of each row')
    crest.add_argument('--threads', type = int, help = 'number of CPU cores (default: all)')
    crest.add_argument('--crest', default = 'crest', metavar = 'PATH', help = 'path of the program')
    crest.add_argument('--retry', action = 'store_true', help = 'repeat searches that failed')
    crest.add_argument('--stale-after', type = float, default = _db.StaleAfter/60, metavar = 'MIN',
                       help = 'take over a search without a sign of life for so many minutes: its '
                              'process was killed (default: %(default)g)')
    # filter
    filt = commands.add_parser(
        'filter', help = 'mark the conformers for a more expensive calculation',
        description = 'Marks the conformers of each stereomer that are different from each other '
                      '(key selected of the database). The others get the reason in the key left_out. '
                      'Nothing is deleted, and a new run replaces the marks. Optimize the structures first.')
    filt.add_argument('db', help = 'database')
    filt.add_argument('--model', help = 'model of the optimized structures, or UFF for the generated ones; '
                                        'not needed if there is only one')
    filt.add_argument('--select', help = select_help)
    filt.add_argument('--ewin', type = float, metavar = 'KCAL',
                      help = 'highest energy relative to the lowest conformer of the stereomer, kcal/mol '
                             '(default: no limit). Not for UFF and xTB, whose energies do not follow DFT')
    filt.add_argument('--rmsd', type = float, default = _filter.DefaultRMSD, metavar = 'A',
                      help = 'conformers closer than this are equal, A (default: %(default)g)')
    filt.add_argument('--max', type = _Share, metavar = 'N',
                      help = 'no more than N conformers of each stereomer, or a share of the different ones such '
                             'as 33%%: those that differ most from each other, the lower ones first')
    # import
    imp = commands.add_parser(
        'import', help = 'xyz-files of epic-mace, also optimized ones, into a database',
        description = 'Adds the xyz-files made by epic-mace in a folder and its subfolders to a database, with the '
                      'results of the optimizations with UMA or xTB. The files are not changed. The database is '
                      'made if it does not exist. What it has already is skipped, so the command can be repeated '
                      'when there are new results.')
    imp.add_argument('db', help = 'database')
    imp.add_argument('folder', help = 'folder with the xyz-files; put the path in quotes if it has spaces')
    imp.add_argument('--fmax', type = float, default = 0.05,
                     help = 'convergence threshold of the forces that the optimizations had, eV/A (default: %(default)s)')
    # export
    exp = commands.add_parser(
        'export', help = 'xyz-files and tables',
        description = 'Writes the structures as xyz-files with the tables of epic-mace')
    exp.add_argument('db', help = 'database')
    exp.add_argument('out_dir', nargs = '?', default = './', help = 'output directory')
    exp.add_argument('--select', help = select_help)
    # status
    stat = commands.add_parser(
        'status', help = 'overview of the campaign',
        description = 'Prints the numbers of structures and optimizations of each system')
    stat.add_argument('db', help = 'database')

    return parser


#%% Commands

def optimize(args):
    '''Runs the optimization'''
    if args.lowest is not None and args.lowest < 1:
        raise ValueError('--lowest must be a positive integer')
    if args.multiplicity is not None and args.multiplicity < 1:
        raise ValueError('--multiplicity must be a positive integer')
    if args.fmax <= 0 or args.steps < 1:
        raise ValueError('--fmax and --steps must be positive')
    if args.stale_after < 0:
        raise ValueError('--stale-after must not be negative')
    # batch systems stop a job with SIGTERM; it has to release its conformer
    signal.signal(signal.SIGTERM, lambda *_: sys.exit(143))
    counts = _db.OptimizeDatabase(
        args.db, args.select, args.lowest, charge = args.charge,
        multiplicity = args.multiplicity, model = args.model, device = args.device,
        fmax = args.fmax, steps = args.steps, optimizer = args.optimizer, retry = args.retry,
        source = args.source,
        stale_after = 60*args.stale_after, progress = lambda text: print(text, flush = True))
    text = ', '.join(f'{n} {key}' for key, n in counts.items() if n)
    print(text or 'no conformers match the selection')
    if counts['skipped failed'] or counts['skipped not converged']:
        print('use --retry to repeat the optimizations that failed or did not converge')
    if counts['running elsewhere']:
        print('conformers running elsewhere belong to other processes; if such a process was '
              f'killed, run the same command again after {args.stale_after:g} min (--stale-after)')


def crest(args):
    '''Runs the search for conformers'''
    if args.multiplicity is not None and args.multiplicity < 1:
        raise ValueError('--multiplicity must be a positive integer')
    if args.ewin <= 0:
        raise ValueError('--ewin must be positive')
    if args.threads is not None and args.threads < 1:
        raise ValueError('--threads must be a positive integer')
    if args.stale_after < 0:
        raise ValueError('--stale-after must not be negative')
    signal.signal(signal.SIGTERM, lambda *_: sys.exit(143))
    counts = _db.SearchDatabase(
        args.db, args.select, args.model, args.charge, args.multiplicity, args.effort, args.ewin,
        args.threads, args.crest, args.retry, 60*args.stale_after,
        progress = lambda text: print(text, flush = True))
    new = counts.pop('new conformers')
    text = ', '.join(f'{n} {key}' for key, n in counts.items() if n)
    print(f'stereomers: {text}; {new} new conformers' if text else 'no conformers match the selection')
    if counts['skipped failed']:
        print('use --retry to repeat the searches that failed')
    if counts['running elsewhere']:
        print('stereomers running elsewhere belong to other processes; if such a process was '
              f'killed, run the same command again after {args.stale_after:g} min (--stale-after)')


def filter_conformers(args):
    '''Marks conformers'''
    if (args.ewin is not None and args.ewin < 0) or args.rmsd <= 0:
        raise ValueError('--ewin must not be negative and --rmsd must be positive')
    counts = _db.FilterDatabase(args.db, args.model, args.select, args.ewin, args.rmsd, args.max,
                                progress = lambda text: print(text, flush = True))
    if not sum(counts.values()):
        print('no structures match the selection')
        return
    print('total: ' + ', '.join(f'{n} {key}' for key, n in counts.items()))
    print('use the selected ones with --select selected=True')


def import_files(args):
    '''Reads xyz-files'''
    if args.fmax <= 0:
        raise ValueError('--fmax must be positive')
    counts = _import.ImportFolder(args.db, args.folder, args.fmax, progress = lambda text: print(text, flush = True))
    print('added: ' + ', '.join(f'{counts[key]} {key}' for key in ('complexes', 'stereomers', 'conformers')) +
          f', {counts["optimized"]} optimized structures')
    if counts['skipped']:
        print(f'{counts["skipped"]} structures were in the database already')
    if counts['left out']:
        print(f'{counts["left out"]} files were left out, see above')
    if not any(counts.values()):
        print(f'no xyz-files in {args.folder}')


def export(args):
    '''Writes xyz-files'''
    n_confs, n_opt = _db.ExportDatabase(args.db, args.out_dir, args.select)
    print(f'exported {n_confs} conformers and {n_opt} optimized structures to {args.out_dir}')


def status(args):
    '''Prints the overview'''
    rows = _db.Overview(args.db)
    if not rows:
        print('no structures of epic-mace')
        return
    total = {key: '' if key in ('charge', 'multiplicity') else sum(row[key] for row in rows)
             for key in rows[0] if key != 'name'}
    total = dict(name = 'total', **total)
    lines = [list(rows[0])] + [[str(val) for val in row.values()] for row in rows + [total]]
    widths = [max(len(line[k]) for line in lines) for k in range(len(lines[0]))]
    for line in lines:
        print('  '.join([line[0].ljust(widths[0])] +
                        [x.rjust(w) for x, w in zip(line[1:], widths[1:])]))


def main():
    '''Main function'''
    args = get_parser().parse_args()
    try:
        {'optimize': optimize, 'crest': crest, 'filter': filter_conformers,
         'import': import_files, 'export': export, 'status': status}[args.command](args)
    except (ValueError, ImportError, _uma.UMAError, _xtb.XTBError, _crest.CRESTError) as e:
        print(f'Error: {e}', file = sys.stderr)
        sys.exit(1)
    except KeyboardInterrupt:
        print('interrupted; run the same command again to continue', file = sys.stderr)
        sys.exit(130)


#%% Main code

if __name__ == '__main__':

    main()
