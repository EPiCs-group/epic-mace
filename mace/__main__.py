'''Generates 3D coordinates for the given complexes'''

#%% Imports

import re, sys, os, csv
import argparse, yaml
from itertools import product

import mace
from mace._smiles_parsing import _SetLabel


#%% Preparing arguments

class MaceInputError(Exception):
    '''Custom exception for capturing the known errors'''
    def __init__(self, message):
        super().__init__('Input error: ' + message)


def get_parser():
    '''Generates CLI parser'''
    # subs flags are defined in epilog and parsed from unknown arguments
    parser = argparse.ArgumentParser(
        prog = 'epic-mace',
        description = f'epic-mace v. {mace.__version__}. '
                       'CLI tool for stereomer search and 3D coordinates generation of '
                       'mononuclear metal complexes with built-in OH, SP, TET, '
                       'SPY, TBP, and SAN coordination geometries. '
                       'For more details see https://epic-mace.readthedocs.io/en/latest/',
        epilog = '  --R1, --R2, etc.      lists of substituent names. If substituent name '
                 'is not described in substituents file, the run stops with an error. '
                 'Must be specified if complex contains the corresponding substituents',
        formatter_class = argparse.RawTextHelpFormatter
    )
    # input/output files
    parser.add_argument(
        'out_dir', type = str, nargs = '?', default = './',
        help = 'directory to store epic-mace output'
    )
    inpf = parser.add_argument_group(title = 'Input file')
    inpf.add_argument(
        '--input', type = str,
        help = 'epic-mace input file; if provided, other parameters will be ignored'
    )
    # structure
    struct = parser.add_argument_group(
        title = 'Complex structure',
        description = 'Parameters describing the complex structure. --complex '
                      'and (--ligands, --CA) are mutually exclusive, but one of '
                      'these parameter groups is required'
    )
    struct.add_argument(
        '--name', type = str,
        help = 'name of the complex; required if --input is not specified'
    )
    struct.add_argument(
        '--geom', type = str, choices = ['OH', 'SP', 'TET', 'SPY', 'TBP', 'SAN'],
        help = 'molecular geometry of the central atom:\n'
               '  - OH: octahedral\n'
               '  - SP: square-planar\n'
               '  - TET: tetrahedral\n'
               '  - SPY: square-pyramidal\n'
               '  - TBP: trigonal-bipyramidal\n'
               '  - SAN: sandwich (two-opposed haptic centroids)\n'
               'required if --input is not specified'
    )
    struct.add_argument(
        '--complex', type = str,
        help = 'SMILES of the complex; required if --input is not specified'
    )
    struct.add_argument(
        '--ligands', type = str, nargs = '+',
        help = 'list of ligands\' SMILES; required if --input is not specified'
    )
    struct.add_argument(
        '--CA', type = str,
        help = 'SMILES of the central atom; required if --input is not specified'
    )
    struct.add_argument(
        '--res-structs', type = int, default = 1,
        help = 'maximal number of resonance structures'
    )
    # stereomers
    stereo = parser.add_argument_group(
        title = 'Stereomer search',
        description = 'Parameters of the stereomer search'
    )
    stereo.add_argument(
        '--regime', default = 'all', choices = ['all', 'CA', 'ligands', 'none'],
        help = 'type of the stereomer search:\n'
               '  - all: iterates over all stereocenters\n'
               '  - ligands: iterates over ligand\'s stereocenters only\n'
               '  - CA: changes configuration of central atom only\n'
               '  - none: do not search for other stereomers'
    )
    stereo.add_argument(
        '--exhaustive', action = 'store_true',
        help = 'exhaustive search: no stereomer is removed by the empirical\n'
               'rules (--trans-cycle, --mer-rule); 3D generation is tried for\n'
               'all of them, and the outcome for each stereomer is written\n'
               'to the file <name>_stereomers.txt'
    )
    stereo.add_argument(
        '--numbering', default = 'template', choices = ['template', 'legacy'],
        help = 'order of atoms in xyz-files and of isomers:\n'
               '  - template: central atom, donor atoms, other atoms of the\n'
               '    core, substituents; the atoms of the core have the same\n'
               '    numbers for all substituents and all isomers; isomers\n'
               '    are sorted by their family codes\n'
               '  - legacy: as in the previous versions'
    )
    stereo.add_argument(
        '--iupac-suffix', action = 'store_true',
        help = 'add the IUPAC stereodescriptor to the names of xyz-files:\n'
               '<name>_iso0_OC-6-32-C.xyz; a prime is written as "p"'
    )
    stereo.add_argument(
        '--get-enantiomers', action = 'store_true',
        help = 'returns both enantiomers for chiral structures'
    )
    stereo.add_argument(
        '--trans-cycle', default = None, type = int,
        help = 'minimal size of the chelate ring (the metal included) for '
               'which two neighboring donor atoms may be trans to each other. '
               'If not specified, such arrangement is considered as impossible'
    )
    stereo.add_argument(
        '--mer-rule', action = 'store_true',
        help = 'applies empirical rule forbidding fac- configuration for '
               'the "rigid" DA-DA-DA fragments of the ligand'
    )
    # conformers
    confs = parser.add_argument_group(
        title = '3D generation',
        description = 'Parameters of generation of 3D atomic coordinates'
    )
    confs.add_argument(
        '--num-confs', type = int, default = 10,
        help = 'number of conformers to generate'
    )
    confs.add_argument(
        '--rms-thresh', type = float, default = 0.0,
        help = 'drops one of two conformers if their RMSD is less than this threshold.'
    )
    # conformers filtration
    confs = parser.add_argument_group(
        title = 'Postprocessing of conformers',
        description = 'Parameters for representative selection of low-energy conformers'
    )
    confs.add_argument(
        '--num-repr-confs', type = int, default = None,
        help = 'maximal number of conformers to select. If not specified, '
               'no post-processing is performed'
    )
    confs.add_argument(
        '--e-rel-max', type = float, default = 25.0,
        help = 'maximal relative energy of conformer not to be dropped from consideration'
    )
    confs.add_argument(
        '--drop-close-energy', action = 'store_true',
        help = 'if specified, drops one of two conformers with difference in energy '
               'less than 0.1 kcal/mol'
    )
    # substituents
    subs = parser.add_argument_group(
        title = 'Substituents',
        description = 'Info on substituents to modify the core structure'
    )
    subs.add_argument(
        '--substituents-file', type = str, default = './substituents.yaml',
        help = 'YAML-formatted file containing substituents\' name-SMILES mapping; required if substituents are used'
    )
    
    return parser


def read_subs(unknown):
    '''Extracts Rs from unknown arguments'''
    idxs = [int(arg[3:]) for arg in unknown if re.search(r'^--R\d+$', arg)]
    if 0 in idxs:
        raise MaceInputError('--R0 substituent is forbidden; use --R1, etc.')
    # set parser
    subs = argparse.ArgumentParser(prog = 'epic-mace') # prog name for errors
    for idx in sorted(set(idxs)):
        subs.add_argument(f'--R{idx}', type = str, nargs = '+')
    # parse Rs & detect unknown at the same time
    subs_args = subs.parse_args(unknown)
    
    return subs_args


def get_args_from_file(path):
    '''Extracts script parameters from an input file'''
    if not os.path.isfile(path):
        raise MaceInputError('Specified input file does not exist')
    with open(path, 'r', encoding = 'utf-8') as inpf:
        try:
            args = yaml.safe_load(inpf)
        except Exception as e:
            raise MaceInputError('Bad-formatted input file:\n' + str(e))
    if args is None:
        raise MaceInputError('Input file is empty')
    if not isinstance(args, dict):
        raise MaceInputError('Bad-formatted input file: "parameter: value" '
                             'lines are expected')
    
    return args


_BoolName = 'YAML reads the names yes, no, on, off, true and false as logical values; ' \
            'put such a name in quotes (e.g. "NO") in {}'


def args_to_command(args):
    '''Generates terminal command from the dictionary'''
    cmd = [str(args.get('out_dir') or './')]
    for key, val in args.items():
        if key == 'out_dir' or val is None:
            continue
        if type(val) == list:
            if any(isinstance(_, bool) for _ in val):
                raise MaceInputError(_BoolName.format(f'the list {key} of the input file'))
            cmd += [f'--{key}'] + [str(_) for _ in val]
        elif type(val) == bool:
            if val: cmd.append(f'--{key}')
        else:
            cmd += [f'--{key}', str(val)]
    
    return cmd


def parse_arguments(parser, cmd):
    '''Parses the command without --R1, --R2, etc. with their values, and
    returns them separately. Otherwise the first substituent could be taken
    for the output directory'''
    known, subs = [], []
    target = known
    for arg in cmd:
        if arg.startswith('--'):
            target = subs if re.search(r'^--R\d+$', arg) else known
        target.append(arg)
    args, unknown = parser.parse_known_args(known)
    
    return args, unknown + subs


def read_arguments():
    '''Reads arguments from command line or input file'''
    # parse known args
    parser = get_parser()
    args, unknown = parse_arguments(parser, sys.argv[1:])
    # read from input file
    if args.input:
        cmd = args_to_command(get_args_from_file(args.input))
        args, unknown = parse_arguments(parser, cmd)
    # parse substituents
    subs_args = read_subs(unknown)
    
    return {**args.__dict__, **subs_args.__dict__}


def check_sub(smiles, name):
    '''Checks if SMILES satisfies requirements for substituents (contains
    exactly one single-bonded dummy atom)
    
    Arguments:
        smiles (str): SMILES of the substituent
        name (str): name of the substituent (for the error message)
    '''
    try:
        mol = mace.MolFromSmiles(smiles)
    except Exception:
        raise MaceInputError(f'Bad substituent {name}: {smiles}\nCannot read the SMILES string')
    dummies = [_ for _ in mol.GetAtoms() if _.GetSymbol() == '*']
    if len(dummies) != 1:
        raise MaceInputError(f'Bad substituent {name}: {smiles}\nSubstituent must contain exactly one dummy atom')
    if len(dummies[0].GetNeighbors()) != 1:
        raise MaceInputError(f'Bad substituent {name}: {smiles}\nSubstituent\'s dummy must be bonded to exactly one atom by single bond')
    if str(dummies[0].GetBonds()[0].GetBondType()) != 'SINGLE':
        raise MaceInputError(f'Bad substituent {name}: {smiles}\nSubstituent\'s dummy must be bonded to exactly one atom by single bond')
    
    return


def get_subs(args, struct):
    '''Checks substituents and returns them as addend to parameters'''
    # compare Rs in args and stars in struct
    isotopes = set()
    smis = args[struct] if struct == 'ligands' else [args['complex']]
    for smiles in smis:
        mol = mace.MolFromSmiles(smiles)
        for a in mol.GetAtoms():
            if not a.GetAtomicNum() and not a.GetAtomMapNum() and a.GetIsotope():
                isotopes.add(a.GetIsotope())
    Rs_mol = set([f'R{i}' for i in isotopes])
    Rs_inp = set([k for k in args if re.search(r'^R\d+$', k)])
    if Rs_mol.difference(Rs_inp):
        diff = ', '.join(Rs_mol.difference(Rs_inp))
        msg = f'Some substituents are not defined in the input: {{{diff}}}'
        raise MaceInputError(msg)
    if Rs_inp.difference(Rs_mol):
        diff = ', '.join(Rs_inp.difference(Rs_mol))
        msg = f'Excessive substituents in the input: {{{diff}}}'
        raise MaceInputError(msg)
    # check if empty
    Rs = sorted(list(Rs_mol))
    if not Rs:
        return {}
    # read a file
    path = args['substituents_file']
    if not os.path.exists(path):
        raise MaceInputError(f'Substituent file does not exist: {path}')
    with open(path, 'r', encoding = 'utf-8') as inpf:
        try:
            subs_info = yaml.safe_load(inpf)
        except Exception as e:
            raise MaceInputError('Bad-formatted substituents file:\n' + str(e))
    if not isinstance(subs_info, dict):
        raise MaceInputError(f'Bad-formatted substituents file: "name: SMILES" lines are expected in {path}')
    if any(isinstance(key, bool) for key in subs_info):
        raise MaceInputError(_BoolName.format(f'the substituents file {path}'))
    # prepare subs
    outp = {}
    for R in Rs:
        subs = args[R]
        addend = []
        if len(subs) != len(set(subs)):
            raise MaceInputError(f'Repeating substituent in --{R}')
        for sub in subs:
            # the name is used in directory and file names
            if re.search(r'[\\/]', str(sub)):
                raise MaceInputError(f'Substituent name must not contain slashes: {sub}')
            if sub not in subs_info:
                raise MaceInputError(f'Missing substituent {sub}, please define it in substituents file')
            smiles = subs_info[sub]
            check_sub(smiles, sub)
            addend.append( (sub, smiles) )
        outp[R] = addend
    
    return outp


def check_arguments(args):
    '''Checks prepared arguments and returns parameters for the job'''
    params = {}
    # check output dir
    if not os.path.isdir(args['out_dir']):
        raise MaceInputError('Specified output directory does not exist')
    params['out_dir'] = args['out_dir']
    
    # check structure
    for key in ('name', 'geom'):
        if not args[key]:
            raise MaceInputError(f'--{key} is not specified')
        params[key] = args[key]
    # the name is used as a directory and file name
    if re.search(r'[\\/]', args['name']) or args['name'] in ('.', '..'):
        raise MaceInputError('--name must not contain slashes: it is used '
                             'as the name of the output directory')
    # check mutually exclusive params in structure
    has_complex = bool(args['complex'])
    has_ligands = args['ligands'] and args['CA']
    if has_complex and (args['ligands'] or args['CA']):
        raise MaceInputError('Both --complex and (--ligands, --CA) are specified')
    if not has_complex and not has_ligands:
        raise MaceInputError('Specify either --complex or both --ligands and --CA')
    # check SMILES
    if has_complex:
        # --complex
        try:
            smiles = args['complex']
            _ = mace.MolFromSmiles(smiles)
        except Exception:
            raise MaceInputError(f'--complex: unreadable SMILES: {smiles}')
        params['complex'] = args['complex']
    elif has_ligands:
        # --ligands
        try:
            for smiles in args['ligands']:
                _ = mace.MolFromSmiles(smiles)
        except Exception:
            raise MaceInputError(f'--ligands: unreadable SMILES: {smiles}')
        params['ligands'] = args['ligands']
        # --CA
        try:
            smiles = args['CA']
            _ = mace.MolFromSmiles(smiles)
        except Exception:
            raise MaceInputError(f'--CA: unreadable SMILES: {smiles}')
        params['CA'] = args['CA']
    # resonance
    if args['res_structs'] < 1:
        raise MaceInputError('--res-structs must be a positive integer')
    params['res_structs'] = args['res_structs']
    
    # stereomer search
    if args['trans_cycle'] is not None:
        if args['trans_cycle'] < 1:
            raise MaceInputError('--trans-cycle must be a positive integer')
    # no need to check others
    if args['exhaustive'] and args['regime'] == 'none':
        raise MaceInputError('--exhaustive cannot be used with --regime none')
    for key in ('regime', 'exhaustive', 'get_enantiomers', 'trans_cycle', 'mer_rule', 'numbering',
                'iupac_suffix'):
        params[key]  = args[key]
    
    # 3D generation
    if args['num_confs'] < 1:
        raise MaceInputError('--num-confs must be a positive integer')
    if args['rms_thresh'] < 0:
        raise MaceInputError('--rms-thresh must be zero or a positive real number')
    for key in ('num_confs', 'rms_thresh'):
        params[key] = args[key]
    
    # 3D post-processing
    if args['num_repr_confs'] is not None and args['num_repr_confs'] < 1:
        raise MaceInputError('--num-repr-confs must be a positive integer')
    if args['e_rel_max'] <= 0:
        raise MaceInputError('--e-rel-max must be a positive real number')
    for key in ('num_repr_confs', 'e_rel_max', 'drop_close_energy'):
        params[key] = args[key]
    
    # get subs
    struct = 'complex' if 'complex' in params else 'ligands'
    subs = get_subs(args, struct)
    params['subs'] = subs
    
    return params



#%% Generation

def prepare_complexes(params):
    '''Prepares complexes for stereomer search'''
    # combine ligands to complex
    if 'complex' not in params:
        X = mace.ComplexFromLigands(params['ligands'], params['CA'], params['geom'])
        params['complex'] = mace.MolToSmiles(X.mol)
    # add subs
    core = mace.MolFromSmiles(params['complex'])
    systems = []
    if not params['subs']:
        X = mace.ComplexFromMol(core, params['geom'], params['res_structs'])
        if params['regime'] not in ('none', 'ligands'):
            for idx in X._DAs:
                _SetLabel(X.mol.GetAtomWithIdx(idx), 1)
            # keep the requested number of resonance structures
            X = mace.ComplexFromMol(X.mol, X.geom, params['res_structs'])
        X.numbering = params.get('numbering', 'template')
        systems.append( (params['name'], X) )
    else:
        Rs = list(params['subs'].keys())
        for subs_info in product(*params['subs'].values()):
            # prepare subs
            sub_names, sub_smis = zip(*subs_info)
            fullname = f'{params["name"]}_{"_".join(sub_names)}'
            subs = {R: mace.MolFromSmiles(smi) for R, smi in zip(Rs, sub_smis)}
            # get base complex
            # the template gives the atoms of the core the same numbers
            # for all substituents
            mol, template = mace.Template.FromCore(core, subs)
            X = mace.ComplexFromMol(mol, params['geom'], params['res_structs'])
            # reset map numbers; the "ligands" regime needs the input donor
            # labels, as in the branch without substituents
            if params['regime'] not in ('none', 'ligands'):
                for idx in X._DAs:
                    _SetLabel(X.mol.GetAtomWithIdx(idx), 1)
                # keep the requested number of resonance structures
                X = mace.ComplexFromMol(X.mol, X.geom, params['res_structs'])
            X.numbering = params.get('numbering', 'template')
            X.SetTemplate(template)
            if fullname in [name for name, _ in systems]:
                raise ValueError(f'two combinations of substituents give the same name {fullname}; '
                                 'rename the substituents')
            systems.append( (fullname, X) )
    # get repeating complexes
    repeats = []
    if params['regime'] == 'none':
        # compare them as complexes
        N = len(systems)
        for i in range(N - 1):
            name_i, X_i = systems[i]
            if name_i in repeats:
                continue
            for j in range(i + 1, N):
                name_j, X_j = systems[j]
                if X_i.IsEqual(X_j):
                    repeats.append(name_j)
    else:
        # compare as mol SMILES
        N = len(systems)
        for i in range(N - 1):
            name_i, X_i = systems[i]
            if name_i in repeats:
                continue
            smi_i = mace.MolToSmiles(X_i.mol)
            for j in range(i + 1, N):
                name_j, X_j = systems[j]
                smi_j = mace.MolToSmiles(X_j.mol)
                if smi_i == smi_j:
                    repeats.append(name_j)
    # drop repeats
    systems = {name: X for name, X in systems if name not in repeats}
    
    return systems


_IsomerColumns = ['name', 'iso', 'iupac', 'skew_line', 'ligand_stereo',
                  'iupac_status', 'iupac_reason', 'trex', 'trex_status', 'trex_reason',
                  'family_code', 'equivalent_codes', 'mirror_code', 'chiral',
                  'mirror_dropped', 'rule_flags', 'n_confs', 'E_min', 'E_rel',
                  'failure', 'file']
_ConformerColumns = ['name', 'iso', 'iupac', 'trex', 'family_code', 'file', 'frame', 'conf', 'E',
                     'iupac_verified']


def write_tables(params):
    '''Writes the tables of isomers and of written conformers of the run'''
    tables = params.get('tables')
    if tables is None:
        return
    for key, columns in (('isomers', _IsomerColumns), ('conformers', _ConformerColumns)):
        path = os.path.join(params['out_dir'], f'{params["name"]}_{key}.csv')
        with open(path, 'w', newline = '', encoding = 'utf-8') as outf:
            writer = csv.DictWriter(outf, fieldnames = columns)
            writer.writeheader()
            writer.writerows(tables[key])
    
    return


def save_isomers(Xs, fullname, params, records = None):
    '''Saves generated structures as xyz files and adds them to the tables
    of the run; records are the results of an exhaustive search'''
    # complex dir
    path_dir = os.path.join(params['out_dir'], fullname)
    if not os.path.exists(path_dir):
        os.mkdir(path_dir)
    tables = params.setdefault('tables', {'isomers': [], 'conformers': []})
    # save xyz-files
    info = {'n_iso': len(Xs), 'no_confs': [], 'iupac': []}
    rows = []
    for i, X in enumerate(Xs):
        try:
            stereo = X.GetStereoInfo()
        except ValueError:
            stereo = {}
        n = X.GetNumConformers()
        row = {'name': fullname, 'iso': i,
               'rule_flags': ';'.join(getattr(X, 'rule_flags', ())),
               'n_confs': n, 'E_min': None, 'E_rel': None,
               'failure': '', 'file': ''}
        for key in ('family_code', 'mirror_code', 'chiral', 'mirror_dropped'):
            row[key] = stereo.get(key)
        row['equivalent_codes'] = ';'.join(stereo.get('equivalent_codes') or [])
        row.update(X._GetIUPACSummary())
        row.update(X._GetTREXSummary())
        rows.append(row)
        text = ' '.join(x for x in (row['iupac'], row['skew_line'], row['ligand_stereo']) if x) \
               or 'no IUPAC descriptor'
        if row['iupac_status'] != 'assigned':
            text += f' ({row["iupac_status"]}: {row["iupac_reason"]})'
        info['iupac'].append(f'  iso{i}  {text}')
        suffix = ''
        if params.get('iupac_suffix') and row['iupac']:
            suffix = '_' + row['iupac'].replace("'", 'p')
        if not n:
            info['no_confs'].append(i)
            row['failure'] = 'no conformers generated'
            if records is not None and records[i]['failure']:
                row['failure'] = records[i]['failure']
            continue
        row['E_min'] = min(X.GetConfEnergy(k) for k in range(n))
        row['file'] = f'{fullname}/{fullname}_iso{i}{suffix}.xyz'
        path = os.path.join(path_dir, f'{fullname}_iso{i}{suffix}.xyz')
        if params['num_repr_confs']:
            idxs = X.GetRepresentativeConfs(params['num_repr_confs'],
                                            params['e_rel_max'],
                                            params['drop_close_energy'])
        else:
            idxs = None
        X.ToMultipleXYZ(path, idxs)
        confs = list(range(n)) if idxs is None else list(idxs)
        for frame, conf in enumerate(confs):
            try:
                verified = X.GetIUPACDescriptor(conf).get('verified')
            except Exception:
                verified = None
            tables['conformers'].append({'name': fullname, 'iso': i,
                                         'iupac': row['iupac'],
                                         'trex': row['trex'],
                                         'iupac_verified': verified,
                                         'family_code': row['family_code'],
                                         'file': row['file'], 'frame': frame,
                                         'conf': conf,
                                         'E': f'{X.GetConfEnergy(conf):.2f}'})
    Es = [row['E_min'] for row in rows if row['E_min'] is not None]
    for row in rows:
        if row['E_min'] is not None:
            row['E_rel'] = f'{row["E_min"] - min(Es):.2f}'
            row['E_min'] = f'{row["E_min"]:.2f}'
    tables['isomers'] += rows
    write_tables(params)
    # print info message
    msg = f'{fullname}: found {info["n_iso"]} isomers'
    if info['no_confs']:
        bad_idxs = ', '.join([str(_) for _ in info["no_confs"]])
        msg += f'; no confs generated for isomers ## {bad_idxs}'
    print(msg)
    print('\n'.join(info['iupac']))
    
    return


def run_mace_for_system(X, fullname, params):
    '''Generates stereomers and conformers for the complex, saves them and
    returns the list of stereomers (used by the GUI)'''
    # stereomers
    if params['regime'] == 'none':
        if X.err_init:
            raise MaceInputError(f'{fullname}:\n{X.err_init}')
        Xs = [X]
    elif params.get('exhaustive'):
        search = X.FindStereomers(params['regime'], not params['get_enantiomers'],
                                  params['trans_cycle'],
                                  numConfs = params['num_confs'],
                                  rmsThresh = params['rms_thresh'])
        save_isomers(search.stereomers, fullname, params, search.records)
        path = os.path.join(params['out_dir'], fullname,
                            f'{fullname}_stereomers.txt')
        with open(path, 'w', encoding = 'utf-8') as outf:
            outf.write(search.GetTable() + '\n')
        print(f'{fullname}: {search.GetSummary()}')
        return search.stereomers
    else:
        Xs = X.GetStereomers(params['regime'], not params['get_enantiomers'],
                             params['trans_cycle'], params['mer_rule'])
    # conformers
    for X in Xs:
        X.AddConformers(numConfs = params['num_confs'],
                        rmsThresh = params['rms_thresh'])
        X.OrderConfsByEnergy()
    # output
    save_isomers(Xs, fullname, params)
    
    return Xs



#%% Main function

def run_jobs(params):
    '''Generates and saves stereomers for all systems of a run; params are
    the checked parameters (see check_arguments). Returns the stereomers of
    each system (used by the GUI)'''
    # get complexes; a ValueError of the mace package describes what is
    # wrong with the structure
    try:
        jobs = prepare_complexes(params)
    except ValueError as e:
        raise MaceInputError(f'{params["name"]}:\n{e}')
    systems = {}
    for fullname, X in jobs.items():
        try:
            systems[fullname] = run_mace_for_system(X, fullname, params)
        except ValueError as e:
            raise MaceInputError(f'{fullname}:\n{e}')
    
    return systems


def _main():
    '''Generates 3D coordinates for all stereomers of input complexes'''
    run_jobs(check_arguments(read_arguments()))


def main():
    '''Main function (error handler for _main)'''
    try:
        _main()
    except MaceInputError as e:
        # report on stderr with a non-zero exit status, so that calling
        # scripts can detect the failure
        print(e, file = sys.stderr)
        sys.exit(1)

    return



#%% Main code

if __name__ == '__main__':
    
    main()


