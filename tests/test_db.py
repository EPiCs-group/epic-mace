'''Tests of campaigns in an ASE database (mace/_db.py, mace/_cli_db.py, mace/_import.py).
Instead of UMA, which needs a download and a licence, an ASE calculator
with a harmonic potential is used. Needs ase.'''

import json
import os
import signal
import subprocess
import sys
import time

import numpy as np
import pytest

ase = pytest.importorskip('ase')
from ase.calculators.calculator import Calculator, all_changes
from ase.db import connect

import mace
import mace.__main__ as cli
from mace import _cli_db, _db, _import, _uma
from mace.gui import _driver


CoEn2 = {'name': 'Co', 'geom': 'OH', 'ligands': ['[NH2:1]CC[NH2:1]']*2 + ['[Cl-:1]']*2,
         'CA': '[Co+3]', 'num_confs': 2, 'rms_thresh': 0} # equal conformers are kept


class Spring(Calculator):
    '''Pulls every atom to a slightly shifted position of the first geometry
    of a molecule; the shift does not depend on the process'''
    name = 'spring'
    implemented_properties = ['energy', 'forces']

    def __init__(self, delay = 0.0, sigma = 0.05):
        super().__init__()
        self.delay, self.sigma, self.ref, self.infos = delay, sigma, None, []

    def calculate(self, atoms = None, properties = ('energy',), system_changes = all_changes):
        super().calculate(atoms, properties, system_changes)
        time.sleep(self.delay)
        pos = atoms.get_positions()
        if self.ref is None or self.ref.shape != pos.shape or abs(self.ref - pos).max() > 1:
            self.ref = pos + np.random.default_rng(0).normal(0.0, self.sigma, pos.shape)
            self.infos.append(dict(atoms.info))
        d = pos - self.ref
        self.results = {'energy': 2.5*float((d**2).sum()), 'forces': -5.0*d}


def run(tmp_path, db = 'camp.db', **settings):
    '''Runs epic-mace with a database'''
    args = dict(CoEn2, **settings)
    if args.get('complex'):
        del args['ligands'], args['CA']
    path = str(tmp_path / db)
    job = _driver.RunJob(dict(args, db = path), str(tmp_path))
    return path, job


def rows(path, **keys):
    return list(connect(path).select(**keys))


def files(path):
    return {str(p.relative_to(path)): p.read_text(encoding = 'utf-8')
            for p in sorted(path.rglob('*')) if p.is_file()}


#%% Generation

@pytest.mark.parametrize('settings', [
    {},
    {'num_repr_confs': 1},
    {'exhaustive': True, 'num_confs': 1},
])
def test_export_is_identical_to_direct_output(tmp_path, settings):
    direct, db, out = [tmp_path / name for name in ('direct', 'db', 'out')]
    for path in (direct, db, out):
        path.mkdir()
    # the seeds of the test session make the two runs equal
    _driver.RunJob(dict(CoEn2, **settings), str(direct))
    path, _ = run(db, 'Co.db', **settings)
    assert sorted(os.listdir(str(db))) == ['Co.db']    # no xyz-files, tables or lock file
    _db.ExportDatabase(path, str(out))
    expected = files(direct)
    expected.pop(os.path.join('Co', 'Co_stereomers.txt'), None)
    assert files(out) == expected


def test_rows_of_conformers(tmp_path):
    path, job = run(tmp_path)
    found = rows(path)
    assert len(found) == sum(r['n_confs'] for r in job.isomers) == 4
    assert {row.kind for row in found} == {'conformer'}
    assert all(row.total_charge == 1 and row.multiplicity == 1 for row in found)
    assert min(row.dE_UFF for row in found) == 0.0
    assert not any('energy' in row for row in found)     # UFF energies are not in eV
    # the selection syntax of ase.db works with the keys
    assert len(list(connect(path).select('iso=0,iupac_verified=True,E_UFF<1000,Cl=2'))) == 2


def test_charge_and_multiplicity_are_fields(tmp_path):
    path, job = run(tmp_path, num_confs = 1, multiplicity = 5)
    assert 'charge 1, multiplicity 5' in job.log and 'lowest' not in job.log
    calc = Spring()
    _db.OptimizeDatabase(path, 'iso=0', calculator = calc)
    assert calc.infos == [{'charge': 1, 'spin': 5}]
    _db.OptimizeDatabase(path, 'iso=0', calculator = Spring(), charge = 2, multiplicity = 2)
    found = rows(path)
    assert [(row.kind, row.total_charge, row.multiplicity) for row in found] == \
           [('conformer', 1, 5)]*2 + [('optimized', 1, 5), ('optimized', 2, 2)]
    # the column of ase.db agrees with the key, and energies are kept with it
    assert all(abs(row.charge - row.total_charge) < 1e-9 for row in found)
    assert all('energy' in row and 'forces' in row for row in found[2:])
    assert len(rows(path, kind = 'optimized', charge = 2)) == 1
    item, = _db.Overview(path)
    assert (item['charge'], item['multiplicity']) == ('1/2', '2/5')
    # a run with another multiplicity is another set of structures
    with pytest.raises(cli.MaceInputError, match = 'multiplicity'):
        run(tmp_path, num_confs = 1)


def test_impossible_multiplicity(tmp_path):
    with pytest.raises(cli.MaceInputError, match = 'multiplicity 2 is impossible'):
        run(tmp_path, num_confs = 1, multiplicity = 2)
    with pytest.raises(cli.MaceInputError, match = 'specify --db'):
        _driver.RunJob(dict(CoEn2, multiplicity = 1), str(tmp_path))
    path, job = run(tmp_path, num_confs = 1)
    assert 'charge 1, multiplicity 1 (lowest possible' in job.log
    counts = _db.OptimizeDatabase(path, calculator = Spring(), charge = 2)
    assert counts['failed'] == 2
    assert all('multiplicity 1 is impossible for charge 2' in row.error
               for row in rows(path, status = 'failed'))


def test_stereomers_without_conformers_are_kept(tmp_path):
    X = mace.ComplexFromLigands(CoEn2['ligands'], CoEn2['CA'], 'OH')
    Xs = X.GetStereomers('CA')
    Xs[0].AddConformers(numConfs = 1)
    path = str(tmp_path / 'camp.db')
    params = {'out_dir': str(tmp_path), 'db': path, 'num_repr_confs': None,
              'db_settings': {'Co': {'smiles': 'x'}}, 'name': 'Co'}
    cli.save_isomers(Xs, 'Co', params)
    failed, = rows(path, kind = 'no_conformers')
    assert failed.iso == 1 and failed.natoms == 0 and failed.failure == 'no conformers generated'
    _db.ExportDatabase(path, str(tmp_path))
    text = (tmp_path / 'camp_isomers.csv').read_text(encoding = 'utf-8')
    assert 'no conformers generated' in text
    assert _db.Overview(path)[0]['isomers'] == 2


def test_repeated_and_conflicting_runs(tmp_path):
    path, _ = run(tmp_path)
    before = [row.unique_id for row in rows(path)]
    _, job = run(tmp_path)
    assert job.systems == {} and 'already in' in job.log
    with pytest.raises(cli.MaceInputError, match = 'num_confs'):
        run(tmp_path, num_confs = 3)
    assert [row.unique_id for row in rows(path)] == before
    # another complex goes to the same file
    run(tmp_path, name = 'Rh', CA = '[Rh+3]')
    assert {row.name for row in rows(path)} == {'Co', 'Rh'}


def test_a_new_substituent_continues_the_campaign(tmp_path):
    settings = {'name': 'Pt', 'geom': 'SP', 'num_confs': 1, 'regime': 'CA',
                'complex': '[Cl-:1]->[Pt+2](<-[NH3:2])(<-[NH2:3][1*])<-[Cl-:4]'}
    subs = {'substituents_file': str(tmp_path / 'subs.yaml')}
    (tmp_path / 'subs.yaml').write_text('Me: "C*"\nEt: "CC*"\n')
    path, _ = run(tmp_path, R1 = ['Me'], **settings, **subs)
    _, job = run(tmp_path, R1 = ['Me', 'Et'], **settings, **subs)
    assert list(job.systems) == ['Pt_Et']
    assert {row.name for row in rows(path)} == {'Pt_Me', 'Pt_Et'}


def test_bad_input(tmp_path):
    with pytest.raises(cli.MaceInputError, match = 'end with .db'):
        run(tmp_path, 'camp.xyz')
    with pytest.raises(cli.MaceInputError, match = 'directory does not exist'):
        run(tmp_path, os.path.join('missing', 'camp.db'))
    # ase.db refuses such strings, after the generation
    for name in ('17', '1_2', 'nan', '1e5'):
        with pytest.raises(cli.MaceInputError, match = 'read as a number'):
            run(tmp_path, name = name)
    with pytest.raises(ValueError, match = 'does not exist'):
        _db.Overview(str(tmp_path / 'none.db'))
    assert os.listdir(str(tmp_path)) == []


#%% Restored complexes

Restored = {
    'chelates': dict(CoEn2),
    'legacy numbering': dict(CoEn2, numbering = 'legacy'),
    'ferrocene': {'name': 'Fc', 'geom': 'SAN', 'num_confs': 1, 'CA': '[Fe+2]',
                  'ligands': ['[*:1][C-]1C=CC=C1']*2},
    'ethene': {'name': 'Zeise', 'geom': 'SP', 'num_confs': 1, 'CA': '[Pt+2]',
               'ligands': ['[*:1]C=C', '[Cl-:1]', '[Cl-:1]', '[Cl-:1]']},
    'chiral ligand': {'name': 'Pd', 'geom': 'SP', 'num_confs': 1, 'CA': '[Pd+2]',
                      'ligands': ['C[C@H]([NH2:1])C[NH2:1]', '[Cl-:1]', '[Br-:1]']},
    'tetrahedral': {'name': 'Zn', 'geom': 'TET', 'num_confs': 1, 'CA': '[Zn+2]',
                    'ligands': ['[NH3:1]', '[OH2:1]', '[Cl-:1]', '[Br-:1]']},
}


@pytest.mark.parametrize('case', list(Restored))
def test_complex_from_row(tmp_path, case):
    path, job = run(tmp_path, **Restored[case])
    found = rows(path, kind = 'conformer')
    assert found
    for row in found:
        X, Y = job.systems[row.name][row.iso], _db.ComplexFromRow(row)
        assert Y.GetNumConformers() == 1 and Y.geom == X.geom
        assert mace.MolToSmiles(Y.mol) == mace.MolToSmiles(X.mol)
        assert Y._DAs == X._DAs and Y._haptic_DAs == X._haptic_DAs
        N = X.mol3D.GetNumAtoms()    # hydrogens of Cp rings added on export follow
        assert Y._GetExportOrder()[:N] == X._GetExportOrder()[:N]
        a, i = _uma.ConformerToAtoms(X, row.conf)
        b, j = _uma.ConformerToAtoms(Y, row.conf)
        assert i == j and a.info == b.info
        assert list(a.symbols) == list(b.symbols) == list(row.toatoms().symbols)
        # the comment line has the coordinates with four digits
        assert abs(a.positions - row.positions).max() < 1e-9
        assert abs(a.positions - b.positions).max() < 1e-3
        assert X.GetIUPACDescriptor(row.conf) == Y.GetIUPACDescriptor(row.conf)
        # the results are the same as from the original complex
        res_X = _uma.OptimizeConformer(X, row.conf, calculator = Spring(), fmax = 0.01)
        res_Y = _uma.OptimizeConformer(Y, row.conf, calculator = Spring(), fmax = 0.01)
        for key in ('iupac', 'iupac_verified', 'shape_check', 'lost_donors', 'charge',
                    'multiplicity', 'converged'):
            assert res_X[key] == res_Y[key], key
        info_X, info_Y = [json.loads(res['xyz'].splitlines()[1]) for res in (res_X, res_Y)]
        for key in ('smiles', 'smiles3D', 'smiles3Dx', 'conf', 'E', 'geom', 'iupac',
                    'numbering', 'stereo'):
            assert info_X.get(key) == info_Y.get(key), key


#%% Optimization

def test_optimize_and_continue(tmp_path):
    path, _ = run(tmp_path)
    before = {row.id: row.positions.copy() for row in rows(path)}
    calc = Spring()
    counts = _db.OptimizeDatabase(path, lowest = 1, calculator = calc, fmax = 0.02)
    assert counts['done'] == 2 and sum(counts.values()) == 2
    assert calc.infos == [{'charge': 1, 'spin': 1}]*2
    # only the other conformers are left
    counts = _db.OptimizeDatabase(path, calculator = calc, fmax = 0.02)
    assert counts['done'] == 2 and counts['skipped'] == 2 and sum(counts.values()) == 4
    done = rows(path, kind = 'optimized')
    assert len(done) == 4 and sorted(row.start_id for row in done) == sorted(before)
    for row in done:
        start = connect(path).get(id = row.start_id)
        assert np.array_equal(start.positions, before[start.id])
        assert (row.name, row.iso, row.conf, row.iupac) == \
               (start.name, start.iso, start.conf, start.iupac)
        assert row.status == 'done' and row.converged and row.model == 'spring'
        assert row.fmax < 0.02 and row.energy < row.E_start
        assert 0.01 < row.rmsd < 0.2 and row.shape_check == 'kept' and row.n_lost_donors == 0
        # the coordinates and the xyz block are the same structure
        atoms, _ = _uma.ConformerToAtoms(_db.ComplexFromRow(row), row.conf)
        assert abs(atoms.positions - row.positions).max() < 1e-3
    n_confs, n_opt = _db.ExportDatabase(path, str(tmp_path), 'kind=optimized,iso=0')
    assert (n_confs, n_opt) == (0, 2)
    assert (tmp_path / 'optimized' / 'Co_iso0_conf0_spring.xyz').exists()
    assert 'dE_kcal' in (tmp_path / 'camp_optimized.csv').read_text(encoding = 'utf-8')
    item, = _db.Overview(path)
    assert (item['isomers'], item['conformers'], item['optimized']) == (2, 4, 4)


def test_multiplicity_makes_a_separate_result(tmp_path):
    path, _ = run(tmp_path, num_confs = 1)
    _db.OptimizeDatabase(path, 'iso=0', calculator = Spring())
    # given for all, or set for one row as with "ase db ... -k multiplicity=5"
    calc = Spring()
    _db.OptimizeDatabase(path, 'iso=0', calculator = calc, multiplicity = 3)
    assert calc.infos == [{'charge': 1, 'spin': 3}]
    db = connect(path)
    db.update(db.get(kind = 'conformer', iso = 0).id, multiplicity = 5)
    _db.OptimizeDatabase(path, 'iso=0', calculator = Spring())
    done = rows(path, kind = 'optimized')
    assert sorted(row.multiplicity for row in done) == [1, 3, 5]
    # one xyz-file for each result
    _db.ExportDatabase(path, str(tmp_path))
    assert len(list((tmp_path / 'optimized').glob('*.xyz'))) == 3
    # energies of different spin states are not compared
    assert [r['dE_kcal'] for r in _db.OptimizedRows(done)] == [0.0]*3


def test_failures_are_recorded_and_retried(tmp_path):
    path, _ = run(tmp_path, num_confs = 1)

    class Broken(Spring):
        def calculate(self, *args, **kwargs):
            super().calculate(*args, **kwargs)
            if len(self.infos) == 1:
                raise RuntimeError('out of memory')

    counts = _db.OptimizeDatabase(path, calculator = Broken())
    assert counts['failed'] == 1 and counts['done'] == 1
    row, = rows(path, status = 'failed')
    assert row.error == 'RuntimeError: out of memory' and 'energy' not in row
    counts = _db.OptimizeDatabase(path, calculator = Spring())
    assert counts['skipped failed'] == 1 and counts['skipped'] == 1
    counts = _db.OptimizeDatabase(path, calculator = Spring(), retry = True)
    assert counts['done'] == 1 and counts['skipped'] == 1
    assert len(rows(path, kind = 'optimized', status = 'done')) == 2
    assert not any('error' in row for row in rows(path))
    # not converged: the same
    counts = _db.OptimizeDatabase(path, calculator = Spring(), fmax = 1e-4, steps = 1)
    assert counts['not converged'] == 2
    counts = _db.OptimizeDatabase(path, calculator = Spring(), fmax = 1e-4)
    assert counts['skipped not converged'] == 2
    counts = _db.OptimizeDatabase(path, calculator = Spring(), fmax = 1e-4, retry = True)
    assert counts['done'] == 2


def test_interruption_frees_the_conformer(tmp_path):
    path, _ = run(tmp_path, num_confs = 1)

    class Interrupted(Spring):
        def calculate(self, *args, **kwargs):
            raise KeyboardInterrupt

    with pytest.raises(KeyboardInterrupt):
        _db.OptimizeDatabase(path, calculator = Interrupted())
    assert [row.status for row in rows(path, kind = 'optimized')] == ['interrupted']
    assert _db.OptimizeDatabase(path, calculator = Spring())['done'] == 2
    assert len(rows(path, kind = 'optimized')) == 2


def test_running_optimization_is_respected_until_stale(tmp_path):
    path, _ = run(tmp_path, num_confs = 1)
    db = _db.Connect(path)
    start = _db.SelectConformers(db)[0]
    job = {'model': 'spring', 'task': 'omol', 'fmax_target': 0.05, 'total_charge': 1,
           'multiplicity': 1}
    n, keys, _ = _db._Reserve(db, start, job, False, 900)
    counts = _db.OptimizeDatabase(path, calculator = Spring())
    assert counts['running elsewhere'] == 1 and counts['done'] == 1
    counts = _db.OptimizeDatabase(path, calculator = Spring(), stale_after = 0)
    assert counts['done'] == 1
    # the first process comes back too late: the result stays
    with pytest.raises(_db._ReservationLost):
        _db._Finish(db, n, keys, start.toatoms(), 'failed')
    assert db.get(id = n).status == 'done'


#%% Several processes, kills

Worker = '''
import sys
sys.path[:0] = [{tests!r}]
from test_db import Spring, _cli_db, _uma
_uma.GetUMACalculator = lambda *a, **k: Spring(delay = {delay})
sys.argv = ['epic-mace-db', 'optimize', {path!r}, '--fmax', '0.01'] + {args!r}
_cli_db.main()
'''


def worker(path, delay = 0.0, args = ()):
    code = Worker.format(tests = os.path.dirname(os.path.abspath(__file__)), delay = delay,
                         path = path, args = list(args))
    return subprocess.Popen([sys.executable, '-c', code], stdout = subprocess.PIPE,
                            stderr = subprocess.STDOUT, universal_newlines = True)


def wait_for(condition, timeout = 60):
    end = time.time() + timeout
    while not condition():
        assert time.time() < end, 'timeout'
        time.sleep(0.05)


def test_processes_share_the_work(tmp_path):
    path, _ = run(tmp_path, num_confs = 4)
    n = len(rows(path))
    jobs = [worker(path, 0.05) for _ in range(3)]
    texts = [job.communicate(timeout = 120)[0] for job in jobs]
    assert [job.returncode for job in jobs] == [0]*3, texts
    done = rows(path, kind = 'optimized')
    assert sorted(row.start_id for row in done) == list(range(1, n + 1))    # each one once
    assert all(row.status == 'done' for row in done)
    assert sum(text.count(' eV, ') for text in texts) == n


@pytest.mark.skipif(os.name == 'nt', reason = 'POSIX signals')
@pytest.mark.parametrize('sig', ['SIGTERM', 'SIGKILL'])
def test_killed_run_is_continued(tmp_path, sig):
    path, _ = run(tmp_path, num_confs = 1)
    job = worker(path, 0.5)
    wait_for(lambda: rows(path, status = 'running'))
    time.sleep(0.5)
    job.send_signal(getattr(signal, sig))
    job.communicate(timeout = 60)
    status, = [row.status for row in rows(path, kind = 'optimized')]
    args = []
    if sig == 'SIGTERM':
        assert job.returncode == 143 and status == 'interrupted'
    else:
        # nothing can be written; the reservation expires
        assert status == 'running'
        args = ['--stale-after', '0.001']
    job = worker(path, args = args)
    text = job.communicate(timeout = 60)[0]
    assert '2 done' in text, text
    assert [row.status for row in rows(path, kind = 'optimized')] == ['done']*2


#%% Command line

def test_command_line(tmp_path, monkeypatch, capsys):
    path, _ = run(tmp_path, num_confs = 1)

    def call(*args):
        monkeypatch.setattr(sys, 'argv', ['epic-mace-db'] + list(args))
        monkeypatch.setattr(signal, 'signal', lambda *a: None)
        _cli_db.main()
        return capsys.readouterr().out

    monkeypatch.setattr(_uma, 'GetUMACalculator', lambda *a, **k: Spring())
    assert '1 done' in call('optimize', path, '--select', 'iso=1')
    assert rows(path, kind = 'optimized')[0].model == _uma.DefaultModel
    assert 'no conformers match' in call('optimize', path, '--select', 'name=none')
    lines = call('status', path).splitlines()
    assert lines[1].split()[:6] == ['Co', '1', '1', '2', '2', '1'] and lines[-1].startswith('total')
    assert 'exported 2 conformers and 1 optimized' in call('export', path, str(tmp_path))
    for args in (['optimize', path, '--lowest', '0'], ['status', str(tmp_path / 'no.db')],
                 ['export', path, str(tmp_path / 'no')]):
        with pytest.raises(SystemExit) as e:
            call(*args)
        assert e.value.code == 1


#%% Import

def test_import_of_exported_files(tmp_path, monkeypatch, capsys):
    path, _ = run(tmp_path)
    _db.OptimizeDatabase(path, calculator = Spring())
    out = tmp_path / 'my results'
    out.mkdir()
    _db.ExportDatabase(path, str(out))
    before = files(out)
    new = str(tmp_path / 'new.db')

    def call(*args):
        monkeypatch.setattr(sys, 'argv', ['epic-mace-db', 'import', new] + list(args))
        _cli_db.main()
        return capsys.readouterr().out

    n_confs, n_opt = [len(rows(path, kind = kind)) for kind in ('conformer', 'optimized')]
    text = call(str(out))
    assert f'1 complexes, 2 stereomers, {n_confs} conformers, {n_opt} optimized structures' in text, text
    assert 'left out' not in text and files(out) == before
    for kind, keys in (('conformer', ('iupac', 'skew_line', 'family_code', 'chiral', 'geom', 'trex')),
                       ('optimized', ('iupac', 'model', 'converged', 'shape_check', 'family_code'))):
        old = {(row.iso, row.conf): row for row in rows(path, kind = kind)}
        added = {(row.iso, row.conf): row for row in rows(new, kind = kind)}
        assert set(old) == set(added)
        for key, row in added.items():
            assert abs(row.positions - old[key].positions).max() < 1e-3
            assert [row.get(k) for k in keys] == [old[key].get(k) for k in keys]
            assert (row.total_charge, row.multiplicity) == (old[key].total_charge, old[key].multiplicity)
            assert row.E_UFF == pytest.approx(old[key].E_UFF, abs = 0.006)
            if kind == 'optimized':
                assert row.energy == pytest.approx(old[key].energy, abs = 1e-4)
                start = connect(new).get(id = row.start_id)
                assert (start.kind, start.iso, start.conf) == ('conformer',) + key
    # again: nothing new
    assert f'{n_confs + n_opt} structures were in the database already' in call(str(out))
    assert len(rows(new)) == n_confs + n_opt


def test_import_leaves_out_what_it_cannot_use(tmp_path):
    path, _ = run(tmp_path, num_confs = 1)
    _db.OptimizeDatabase(path, calculator = Spring())
    out = tmp_path / 'out'
    out.mkdir()
    _db.ExportDatabase(path, str(out))
    (out / 'water.xyz').write_text('3\nwater\nO 0 0 0\nH 0 0 1\nH 0 1 0\n')
    lines = []
    counts = _import.ImportFolder(str(tmp_path / 'new.db'), str(out), progress = lines.append)
    assert counts['left out'] == 1 and any('water.xyz: not made by MACE' in line for line in lines)
    # optimized structures without the generated ones
    for file in out.rglob('*.xyz'):
        if '"uma"' not in file.read_text(encoding = 'utf-8'):
            file.unlink()
    lines.clear()
    counts = _import.ImportFolder(str(tmp_path / 'other.db'), str(out), progress = lines.append)
    assert counts['optimized'] == 0 and counts['left out'] == 2
    assert any('files with the generated ones' in line for line in lines)
    with pytest.raises(ValueError, match = 'does not exist'):
        _import.ImportFolder(str(tmp_path / 'x.db'), str(tmp_path / 'none'))
