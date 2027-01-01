'''epic-mace GUI (Streamlit). Start it with ``epic-mace-gui``.'''

import os
import re
import tempfile
from importlib.machinery import ModuleSpec

import streamlit as st
import streamlit.components.v1 as components

import mace
from mace import _uma, _chemdraft, _parallel
from mace.__main__ import MaceInputError
from mace.gui import _driver

# Streamlit runs this file as the main module, and new processes for the
# generation would load the main module again, unless it has such a name
__spec__ = ModuleSpec('mace.gui.__main__', None)


#%% Examples

EXAMPLES = {
    'Rh(bipy)(MeCN)Cl, SP': dict(
        name = 'RhCl_MeCN_bipy', geom = 'SP', mode = 'Complex SMILES',
        complex = '[Cl-:1]->[Rh+]<-1(<-[N:2]#CC)<-[N:3]2=CC=CC=C2C2=[N:4]1C=CC=C2',
        regime = 'CA'),
    '[Co(NH3)4Cl2]+, OH': dict(
        name = 'CoCl2_NH3_4', geom = 'OH', mode = 'Complex SMILES',
        complex = '[NH3:1]->[Co+3](<-[NH3:2])(<-[NH3:3])(<-[Cl-:4])(<-[Cl-:5])<-[NH3:6]',
        regime = 'CA'),
    '[Co(en)2Cl2]+, OH, from ligands': dict(
        name = 'CoCl2_en_2', geom = 'OH', mode = 'Ligands + central atom',
        ligands = '[NH2:1]CC[NH2:1]\n[NH2:1]CC[NH2:1]\n[Cl-:1]\n[Cl-:1]',
        CA = '[Co+3]', regime = 'CA'),
    'Ferrocene, SAN': dict(
        name = 'Fe_Cp_2', geom = 'SAN', mode = 'Ligands + central atom',
        ligands = '[*:1][C-]1C=CC=C1\n[*:1][C-]1C=CC=C1', CA = '[Fe+2]',
        regime = 'CA'),
}

GEOMS = {'OH': 'octahedral', 'SP': 'square-planar', 'TET': 'tetrahedral',
         'SPY': 'square-pyramidal', 'TBP': 'trigonal-bipyramidal',
         'SAN': 'sandwich'}


#%% Helpers

def _workdir():
    if 'workdir' not in st.session_state:
        st.session_state.workdir = tempfile.mkdtemp(prefix = 'epic-mace-gui-')
    return st.session_state.workdir


def _new_outdir():
    base = _workdir()
    n = len(os.listdir(base))
    path = os.path.join(base, f'run{n:03d}')
    os.makedirs(path)
    return path


def _viewer(xyz, height = 420, other = None):
    '''3D view of an xyz block; other: a second structure drawn as grey
    lines for comparison'''
    import py3Dmol
    view = py3Dmol.view(width = 640, height = height)
    view.addModel(xyz, 'xyz')
    view.setStyle({'model': 0}, {'stick': {'radius': 0.15}, 'sphere': {'scale': 0.22}})
    view.setStyle({'model': 0, 'elem': 'X'}, {'sphere': {'scale': 0.1, 'color': 'magenta'}})
    if other:
        view.addModel(other, 'xyz')
        view.setStyle({'model': 1}, {'line': {'color': 'grey'}})
    view.zoomTo()
    view.setBackgroundColor('white')
    html = view._make_html()
    if hasattr(st, 'iframe'):
        st.iframe(html, height = height + 10, width = 660)
    else:
        components.html(html, height = height + 10, width = 660)


def _apply_example():
    ex = EXAMPLES.get(st.session_state.example)
    if not ex:
        return
    for key, value in ex.items():
        st.session_state['in_' + key] = value


def _import_file():
    f = st.session_state.get('upload')
    if f is None:
        return
    fmt = os.path.splitext(f.name)[1] or 'mol'
    try:
        smiles, warnings = _chemdraft.SmilesFromStructureFile(
            f.getvalue().decode('utf-8', errors = 'replace'), fmt)
        st.session_state.in_mode = 'Complex SMILES'
        st.session_state.in_complex = smiles
        if st.session_state.get('in_name', 'complex') == 'complex':
            st.session_state.in_name = os.path.splitext(f.name)[0].replace(' ', '_') or 'complex'
        st.session_state.import_msg = ('ok', f'Read {f.name}', warnings)
    except Exception as e:
        st.session_state.import_msg = ('error', f'{f.name}: {e}', [])


def _chemdraft_tool():
    path = st.session_state.get('chemdraft_dir') or None
    try:
        return _chemdraft.ChemDraft(path), None
    except _chemdraft.ChemDraftError as e:
        return None, str(e)


def _svg_img(svg):
    '''HTML image of an SVG text (works whether or not it has an XML header)'''
    import base64
    data = base64.b64encode(svg.encode('utf-8')).decode('ascii')
    return f'<img src="data:image/svg+xml;base64,{data}" style="max-width:100%">'


def _iupac_text(X):
    try:
        return X.GetIUPACDescriptor().get('text')
    except Exception:
        return None


#%% Page

st.set_page_config(page_title = 'epic-mace', layout = 'wide')
st.title(f'epic-mace {mace.__version__}')
st.caption('Stereomers and 3D structures of mononuclear metal complexes, '
           'with optional UMA geometry optimization')

defaults = dict(chemdraft_dir = os.environ.get('CHEMDRAFT_DIR', ''), in_name = 'complex',
                in_geom = 'OH', in_mode = 'Complex SMILES', in_complex = '', in_ligands = '',
                in_CA = '', in_regime = 'all')
for key, value in defaults.items():
    st.session_state.setdefault(key, value)

run = st.button('Run epic-mace', type = 'primary')

with st.sidebar:
    st.header('Structure')
    st.selectbox('Example', ['(none)'] + list(EXAMPLES), key = 'example',
                 on_change = _apply_example)
    name = st.text_input('Name', key = 'in_name')
    geom = st.selectbox('Geometry', list(GEOMS), key = 'in_geom',
                        format_func = lambda g: f'{g} ({GEOMS[g]})')
    mode = st.radio('Input', ['Complex SMILES', 'Ligands + central atom'],
                    key = 'in_mode', horizontal = True)
    if mode == 'Complex SMILES':
        complex_smiles = st.text_area('Complex SMILES', key = 'in_complex', height = 90,
                                      help = 'dative bonds "->" to the central atom; '
                                             'donor atoms labelled with map numbers')
    else:
        ligands_text = st.text_area('Ligand SMILES, one per line', key = 'in_ligands',
                                    height = 110)
        ca_smiles = st.text_input('Central atom SMILES', key = 'in_CA')
    with st.expander('Import a drawn structure (ChemDraft: MOL, CDXML)'):
        st.file_uploader('Structure file', type = ['mol', 'sdf', 'cdxml', 'smi'],
                         key = 'upload', on_change = _import_file,
                         help = 'draw the bonds to the metal as coordination bonds '
                                '(donor -> metal); the donor atoms get label 1')
        msg = st.session_state.get('import_msg')
        if msg:
            (st.success if msg[0] == 'ok' else st.error)(msg[1])
            for w in msg[2]:
                st.warning(w)
    res_structs = st.number_input('Resonance structures', 1, 100, 1)
    with st.expander('Substituents (R1, R2, ...)'):
        subs_yaml = st.text_area('Substituents file (YAML: name: SMILES with one *)',
                                 value = 'H: "[H]*"\nMe: "C*"\nPh: "c1ccccc1*"\n',
                                 height = 110)
        subs_lines = st.text_area('Substituents to use, one line per R ("R1: H Me")',
                                  value = '', height = 70)

    with st.expander('ChemDraft'):
        st.text_input('ChemDraft checkout (for 2D drawings and CDXML)',
                      key = 'chemdraft_dir',
                      help = 'directory of github.com/jgassens/ChemDraft after '
                             '"pnpm install"; default: CHEMDRAFT_DIR')
        tool, why = _chemdraft_tool()
        st.caption(f'found: {tool.path}' if tool else why)

    st.header('Stereomer search')
    regime = st.selectbox('Regime', ['all', 'CA', 'ligands', 'none'], key = 'in_regime')
    exhaustive = st.checkbox('Exhaustive search (no empirical rules)', value = False)
    get_enantiomers = st.checkbox('Keep both enantiomers', value = False)
    trans_cycle = st.number_input('Trans cycle (0 = trans arrangement of '
                                  'neighbouring donors impossible)', 0, 50, 0)
    mer_rule = st.checkbox('Mer rule', value = True)
    numbering = st.selectbox('Numbering', ['template', 'legacy'])

    st.header('3D generation')
    num_confs = st.number_input('Conformers per stereomer', 1, 200, 5)
    rms_thresh = st.number_input('RMSD threshold, A', 0.0, 10.0, 0.1, step = 0.1)
    num_repr = st.number_input('Representative conformers in xyz files (0 = all)', 0, 200, 0)
    e_rel_max = st.number_input('Max. relative energy, kcal/mol', 0.1, 1000.0, 25.0)
    drop_close = st.checkbox('Drop conformers with close energies', value = False)
    n_cores = _parallel.CountCores()
    cores = st.number_input('CPU cores', 1, n_cores, n_cores,
                            help = 'the structures do not depend on it')


def _settings():
    s = dict(name = name.strip(), geom = geom, res_structs = int(res_structs),
             regime = regime, exhaustive = exhaustive, get_enantiomers = get_enantiomers,
             trans_cycle = int(trans_cycle) or None, mer_rule = mer_rule,
             numbering = numbering, num_confs = int(num_confs),
             rms_thresh = float(rms_thresh), num_repr_confs = int(num_repr) or None,
             e_rel_max = float(e_rel_max), drop_close_energy = drop_close,
             cores = int(cores))
    if mode == 'Complex SMILES':
        s['complex'] = complex_smiles.strip()
    else:
        s['ligands'] = [l.strip() for l in ligands_text.splitlines() if l.strip()]
        s['CA'] = ca_smiles.strip()
    for line in subs_lines.splitlines():
        if not line.strip():
            continue
        match = re.match(r'^\s*(R\d+)\s*:(.*)$', line)
        if not match:
            raise MaceInputError(f'Substituents to use: cannot read the line "{line.strip()}"; '
                                 'write it as "R1: H Me"')
        s[match.group(1)] = match.group(2).split()
    return s


if run:
    out_dir = _new_outdir()
    with st.spinner('Searching stereomers and generating conformers...'):
        try:
            job = _driver.RunJob(_settings(), out_dir,
                                 subs_yaml if subs_lines.strip() else None)
            st.session_state.job = job
            st.session_state.error = None
        except MaceInputError as e:
            st.session_state.job = None
            st.session_state.error = str(e)
        except Exception as e:  # unexpected errors are shown, not hidden
            st.session_state.job = None
            st.session_state.error = f'{type(e).__name__}: {e}'

if st.session_state.get('error'):
    st.error(st.session_state.error)

job = st.session_state.get('job')
for text in (job.warnings if job else []):
    st.warning(text)
if job is None:
    st.info('Enter a complex in the sidebar (or pick an example) and press "Run epic-mace".')
    st.stop()

tab_iso, tab_3d, tab_uma, tab_files = st.tabs(
    ['Stereomers', '3D structures', 'UMA optimization', 'Files and log'])

#%% Stereomers

with tab_iso:
    n_iso = sum(len(Xs) for Xs in job.systems.values())
    st.subheader(f'{n_iso} stereomer(s) in {len(job.systems)} system(s)')
    cols = ['name', 'iso', 'iupac', 'skew_line', 'ligand_stereo', 'iupac_status',
            'trex', 'trex_status', 'family_code', 'chiral', 'rule_flags',
            'n_confs', 'E_min', 'E_rel', 'failure']
    st.dataframe([{c: row.get(c) for c in cols} for row in job.isomers],
                 width = 'stretch', hide_index = True)
    st.caption('E_min / E_rel: UFF energies in kcal/mol. Full tables: '
               '"Files and log".')
    tool, why = _chemdraft_tool()
    if st.button('2D drawings with ChemDraft', disabled = tool is None,
                 help = why or 'draws every stereomer'):
        drawings, errors = {}, []
        with st.spinner('Drawing...'):
            for name, Xs in job.systems.items():
                for i, X in enumerate(Xs):
                    try:
                        drawings[(name, i)] = tool.DrawComplex(X)
                    except _chemdraft.ChemDraftError as e:
                        errors.append(f'{name} iso{i}: {e}')
        job.drawings = drawings
        job.drawing_errors = errors
    for e in getattr(job, 'drawing_errors', []):
        st.error(e)
    drawings = getattr(job, 'drawings', {})
    if drawings:
        st.caption('2D drawings show the ligands and their stereocentres; the '
                   'arrangement at the metal is given by the IUPAC descriptor.')
        cols = st.columns(3)
        for k, ((name, i), (svg, warnings)) in enumerate(drawings.items()):
            with cols[k % 3]:
                st.markdown(f'**{name} iso{i}** {_iupac_text(job.systems[name][i]) or ""}')
                st.markdown(_svg_img(svg), unsafe_allow_html = True)
                for w in warnings:
                    st.caption(w)

#%% 3D structures

def _pick(prefix):
    c1, c2, c3 = st.columns(3)
    names = [name for name, Xs in job.systems.items() if Xs]
    if not names:
        st.info('No stereomers were found')
        st.stop()
    sys_name = c1.selectbox('System', names, key = prefix + 'sys')
    Xs = job.systems[sys_name]
    iso = c2.selectbox('Stereomer', list(range(len(Xs))), key = prefix + 'iso',
                       format_func = lambda i: f'iso{i}  ' + (_iupac_text(Xs[i]) or ''))
    confs = job.Conformers(sys_name, iso)
    if not confs:
        c3.write('no conformers')
        return sys_name, iso, None
    conf = c3.selectbox('Conformer (UFF energy)', confs, key = prefix + 'conf',
                        format_func = lambda c: f'conf{c}  E = {Xs[iso].GetConfEnergy(c):.2f}')
    return sys_name, iso, conf


with tab_3d:
    sys_name, iso, conf = _pick('v_')
    if conf is not None:
        X = job.systems[sys_name][iso]
        xyz = X.ToXYZBlock(conf)
        left, right = st.columns([3, 2])
        with left:
            _viewer(xyz)
        with right:
            d = X.GetIUPACDescriptor(conf)
            st.markdown(f"**IUPAC:** {d.get('text') or '-'} ({d.get('status')}; "
                        f"verified on this conformer: {d.get('verified')})")
            try:
                t = X.GetTREX()
                st.markdown(f"**T-REX:** `{t.get('trex_string') or '-'}` ({t.get('trex_status')})")
            except Exception as e:
                st.markdown(f'**T-REX:** export failed ({type(e).__name__}: {e})')
            st.markdown(f'**UFF energy:** {X.GetConfEnergy(conf):.2f} kcal/mol')
            st.download_button('Download xyz', xyz,
                               file_name = f'{sys_name}_iso{iso}_conf{conf}.xyz')
            tool, why = _chemdraft_tool()
            if tool is not None:
                key = (sys_name, iso)
                cache = job.__dict__.setdefault('cdxml', {})
                if key not in cache:
                    try:
                        cache[key] = tool.ExportComplex(X, 'cdxml')[0]
                    except _chemdraft.ChemDraftError as e:
                        cache[key] = None
                        st.error(str(e))
                if cache[key]:
                    st.download_button('Download CDXML (open in ChemDraft)', cache[key],
                                       file_name = f'{sys_name}_iso{iso}.cdxml')
            with st.expander('xyz'):
                st.code(xyz, language = None)

#%% UMA

with tab_uma:
    ok, msg = _uma.Available()
    st.markdown('Optimizes conformers with **UMA** (Meta FAIR Chemistry, '
                '`fairchem-core`), task `omol`. The model is downloaded from '
                'Hugging Face on first use: accept the licence at '
                'https://huggingface.co/facebook/UMA and log in with '
                '`hf auth login`, or paste a token below.')
    if not ok:
        st.warning('UMA optimization is ' + msg)
    models = _uma.AvailableModels() or [_uma.DefaultModel]
    c1, c2, c3 = st.columns(3)
    model = c1.selectbox('Model', models,
                         index = models.index(_uma.DefaultModel) if _uma.DefaultModel in models else 0)
    device = c2.selectbox('Device', ['auto', 'cpu', 'cuda'])
    optimizer = c3.selectbox('Optimizer', ['BFGS', 'LBFGS', 'FIRE', 'BFGSLineSearch'])
    c1, c2, c3 = st.columns(3)
    fmax = c1.number_input('fmax, eV/A', 0.001, 1.0, 0.05, step = 0.01, format = '%.3f')
    steps = c2.number_input('Max. steps', 1, 10000, 500)
    scope = c3.selectbox('Conformers', ['selected', 'lowest', 'all'],
                         format_func = {'selected': 'the selected conformer',
                                        'lowest': 'lowest UFF conformer of each stereomer',
                                        'all': 'all conformers'}.get)
    sys_name, iso, conf = _pick('u_')
    X = job.systems[sys_name][iso]
    q0 = _uma.TotalCharge(X)
    m0 = _uma.DefaultMultiplicity(X, q0) if X.GetNumConformers() else 1
    c1, c2, c3 = st.columns(3)
    charge = c1.number_input('Total charge', -20, 20, q0, key = f'q_{sys_name}_{iso}')
    mult = c2.number_input('Spin multiplicity', 1, 20, m0, key = f'm_{sys_name}_{iso}',
                           help = 'default: lowest compatible with the electron '
                                  'count; set it for high-spin metal centres')
    token = c3.text_input('Hugging Face token (optional)', type = 'password',
                          help = 'used for this optimization only, not stored')
    st.caption('Charge and multiplicity apply to all conformers of the run.')
    if st.button('Optimize with UMA', type = 'primary', disabled = not ok):
        # the Hugging Face library reads the token from the environment
        old_token = os.environ.get('HF_TOKEN')
        if token:
            os.environ['HF_TOKEN'] = token.strip()
        selection = job.Selection(scope, sys_name, iso, conf)
        selection = [s for s in selection if s[2] is not None]
        bar = st.progress(0.0, text = 'loading the model...')
        def progress(k, n, label):
            bar.progress(k / max(n, 1), text = f'{k}/{n}  {label}')
        try:
            _driver.OptimizeSelection(job, selection, progress = progress,
                                      charge = int(charge), multiplicity = int(mult),
                                      model = model, fmax = float(fmax),
                                      steps = int(steps), optimizer = optimizer,
                                      device = None if device == 'auto' else device)
            st.session_state.uma_error = None
        except _uma.UMAError as e:
            st.session_state.uma_error = str(e)
        except Exception as e:
            st.session_state.uma_error = f'{type(e).__name__}: {e}'
        finally:
            if token:
                os.environ.pop('HF_TOKEN')
                if old_token is not None:
                    os.environ['HF_TOKEN'] = old_token
    if st.session_state.get('uma_error'):
        st.error(st.session_state.uma_error)
    if job.uma:
        rows = _driver.UMARows(job)
        st.dataframe(rows, width = 'stretch', hide_index = True)
        moved = [r for r in rows if r['shape_check'] not in ('kept', None)]
        if moved:
            st.warning('The coordination geometry changed on optimization:\n\n' + '\n'.join(
                f"- {r['name']} iso{r['iso']} conf{r['conf']}: {r['shape_check']} "
                f"({r['shape_start']} to {r['shape'] or 'no reference shape'})" for r in moved))
        st.caption('dE: relative to the lowest UMA energy of the system, kcal/mol. '
                   'rmsd: displacement from the MACE structure, A. lost_donors: '
                   'output numbers of donor atoms that moved away from the metal. '
                   'iupac_verified: the optimized geometry keeps the stereodescriptor. '
                   'shape, cshm: nearest ideal polyhedron and the continuous shape '
                   'measure relative to it (0 = ideal), before (_start) and after '
                   'the optimization. shape_check: kept, changed (another '
                   'polyhedron), boundary (between two polyhedra), irregular (far '
                   'from all of them) or donor lost.')
        labels = [f"{r['name']} iso{r['iso']} conf{r['conf']}  dE = {r['dE_kcal']}" for r in rows]
        k = st.selectbox('Show optimized structure', list(range(len(rows))),
                         format_func = lambda i: labels[i])
        r = rows[k]
        res = next(x for x in job.uma if (x['name'], x['iso'], x['confId']) ==
                   (r['name'], r['iso'], r['conf']))
        st.caption('Grey lines: the MACE structure before optimization.')
        start = job.systems[r['name']][r['iso']].ToXYZBlock(r['conf'])
        _viewer(res['xyz'], other = start)
        st.download_button('Download optimized xyz', res['xyz'],
                           file_name = os.path.basename(res['file']))

#%% Files

with tab_files:
    st.download_button('Download all output (zip)', _driver.ZipDirectory(job.out_dir),
                       file_name = f"{job.params['name']}_epic-mace.zip",
                       type = 'primary')
    st.caption(f'Output directory: {job.out_dir}')
    with st.expander('Log', expanded = True):
        st.code(job.log or '(empty)', language = None)
    with st.expander('Conformers table'):
        st.dataframe(job.conformers, width = 'stretch', hide_index = True)
