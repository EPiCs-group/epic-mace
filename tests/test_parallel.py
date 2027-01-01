'''Generation on several CPU cores (mace/_parallel.py): the same structures as
with one core and as with the methods of Complex, clean ends of the processes'''

import os
import signal
import subprocess
import sys
import time

import numpy as np
import pytest

import mace
from mace import _parallel
from mace import __main__ as cli

ROOT = os.path.join(os.path.dirname(os.path.abspath(__file__)), '..')
SNS = ['C[N:1](CC[S:1]C)CC[S:1]C', '[C-:1]#[O+]', '[H-:1]', '[Cl-:1]']


def run(out_dir, cores, **settings):
    '''Runs the command-line tool in this process; returns the stereomers
    and the texts of all files'''
    out_dir.mkdir()
    args = vars(cli.get_parser().parse_args([str(out_dir)]))
    args.update(name = 'X', geom = 'OH', mer_rule = True, num_confs = 3, cores = cores)
    args.update(settings)
    systems = cli.run_jobs(cli.check_arguments(args))
    files = {str(path.relative_to(out_dir)): path.read_text(encoding = 'utf-8')
             for path in out_dir.rglob('*') if path.is_file()}
    return systems, files


@pytest.fixture
def pool_at_once(monkeypatch):
    '''Starts the processes also for short jobs, and lists the tasks that
    were sent to them'''
    monkeypatch.setattr(_parallel, 'InlineTime', -1)
    tasks = []
    submit = _parallel._Pool.Submit

    def count(self, func, args):
        tasks.append(func)
        return submit(self, func, args)

    monkeypatch.setattr(_parallel._Pool, 'Submit', count)
    return tasks


@pytest.mark.parametrize('settings', [
    dict(ligands = SNS, CA = '[Ru+2]', regime = 'CA'),
    dict(ligands = ['[NH2:1]CC[NH2:1]']*2 + ['[Cl-:1]']*2, CA = '[Co+3]', exhaustive = True),
    # a haptic ligand and a ferrocene in the ligand
    dict(ligands = ['[*:1][C-]1C=CC=C1', '[*:1][C-]1C=C(C)C=C1'], CA = '[Fe+2]', geom = 'SAN',
         regime = 'CA'),
    dict(ligands = ['[c-]1([P:1](C)C)cccc1.[c-]1([P:1](C)C)cccc1.[Fe+2]', '[Cl-:1]', '[Cl-:1]'],
         CA = '[Pd+2]', geom = 'SP'),
    dict(complex = '[Cl-:1]->[Pt+2](<-[Cl-:2])(<-[NH3:3])<-[NH3:4]', geom = 'SP', regime = 'none'),
    dict(ligands = SNS, CA = '[Ru+2]', regime = 'CA', numbering = 'legacy', num_confs = 1),
])
def test_same_files_for_any_number_of_cores(tmp_path, pool_at_once, settings):
    _, one = run(tmp_path / 'one', 1, **settings)
    assert not pool_at_once
    _, three = run(tmp_path / 'three', 3, **settings)
    assert pool_at_once
    assert sorted(one) == sorted(three) and len(one) > 2
    for name in one:
        assert one[name] == three[name], name


def test_same_structures_as_methods_of_complex(tmp_path):
    ligands = ['C[S:1]CC[S:1]C', '[Cl-:1]', '[Cl-:1]', '[Cl-:1]', '[NH3:1]']
    systems, _ = run(tmp_path / 'run', 1, ligands = ligands, CA = '[Ru+3]', num_confs = 4)
    # the same complex as the command-line tool starts with
    args = vars(cli.get_parser().parse_args([str(tmp_path)]))
    args.update(name = 'X', geom = 'OH', ligands = ligands, CA = '[Ru+3]')
    X = cli.prepare_complexes(cli.check_arguments(args))['X']
    Xs = X.GetStereomers('all', True, None, True)
    assert len(Xs) == len(systems['X']) > 1
    n_dropped = 0
    for A, B in zip(Xs, systems['X']):
        assert A.GetStereoInfo() == B.GetStereoInfo()
        assert A.GetNumbering() == B.GetNumbering()
        assert mace.MolToSmiles(A.mol) == mace.MolToSmiles(B.mol)
        A.AddConformers(4, rmsThresh = 0.1, randomSeed = _parallel._GetSeed(A))
        A.OrderConfsByEnergy()
        n = A.GetNumConformers()
        n_dropped += 4 - n
        assert B.GetNumConformers() == n
        for i in range(n):
            # equal except for rounding: AddConformers builds the force field
            # of the second and later conformers in another order. Along soft
            # coordinates (a rotating group) this can be some 0.001 A
            assert A.GetConfEnergy(i) == pytest.approx(B.GetConfEnergy(i), abs = 1e-6)
            for mol in ('mol', 'mol3D', 'mol3Dx'):
                a, b = [getattr(_, mol).GetConformer(i).GetPositions() for _ in (A, B)]
                assert np.allclose(a, b, atol = 0.01)
    assert n_dropped # the removal of duplicates was tested


def test_conformers_of_a_stereomer_are_different(tmp_path, pool_at_once):
    # without seeds every new process would repeat the same random numbers
    systems, _ = run(tmp_path / 'run', 3, geom = 'SP', regime = 'none', num_confs = 6, rms_thresh = 0,
                     complex = 'CCCC[NH2:1]->[Pt+2](<-[Cl-:2])(<-[Cl-:3])<-[Cl-:4]')
    X = systems['X'][0]
    assert X.GetNumConformers() == 6
    assert len({X.GetConfEnergy(i) for i in range(6)}) == 6


def test_substituents_and_order_of_tables(tmp_path, pool_at_once):
    subs = tmp_path / 'substituents.yaml'
    subs.write_text('H: "[H]*"\nBu: "CCCC*"\nMe: "C*"\n')
    settings = dict(ligands = ['[1*][N:1](C)C'] + ['[Cl-:1]']*3, CA = '[Pt+2]', geom = 'SP',
                    R1 = ['Bu', 'H', 'Me'], substituents_file = str(subs))
    systems, files = run(tmp_path / 'three', 3, **settings)
    assert list(systems) == ['X_Bu', 'X_H', 'X_Me']
    _, one = run(tmp_path / 'one', 1, **settings)
    assert files == one


def test_database(tmp_path, pool_at_once):
    pytest.importorskip('ase')
    from ase.db import connect
    rows = []
    for cores in (1, 3):
        path = str(tmp_path / f'{cores}.db')
        run(tmp_path / str(cores), cores, db = path, ligands = ['[NH3:1]']*2 + ['[Cl-:1]']*2,
            CA = '[Pt+2]', geom = 'SP')
        rows.append([(row.name, row.iso, row.conf, row.E_UFF, row.positions.tolist())
                     for row in connect(path).select()])
    assert rows[0] == rows[1] and rows[0]


def test_time_limit(tmp_path, pool_at_once):
    # nothing is found in this time: the stereomers are given up
    systems, files = run(tmp_path / 'run', 3, ligands = SNS, CA = '[Ru+2]', regime = 'CA',
                         max_embed_time = 1e-9)
    assert systems['X'] and not any(X.GetNumConformers() for X in systems['X'])
    assert 'no conformers generated' in files['X_isomers.csv']


def test_input_errors(tmp_path, pool_at_once):
    # the error is raised in another process
    with pytest.raises(cli.MaceInputError, match = '(?s)X:\n.*Stereo info for the central atom'):
        run(tmp_path / 'error', 2, ligands = SNS, CA = '[Ru+2]', regime = 'ligands')
    assert pool_at_once
    with pytest.raises(cli.MaceInputError, match = '--cores'):
        run(tmp_path / 'cores', 0, ligands = SNS, CA = '[Ru+2]')


def test_warnings_of_other_processes(tmp_path, pool_at_once):
    # the rules forbid all stereomers of this complex, see
    # test_rules_never_remove_all_stereomers; 3D is skipped by the time limit
    ligand = ('COc1ccc(-c2cc[n:1]c3c2ccc2c(CCc4ccc(CCc5cc[n:1]c6c5ccc5c'
              '(-c7ccc(OC)cc7)cc[n:1]c56)cc4)cc[n:1]c23)cc1')
    with pytest.warns(UserWarning, match = 'removed all stereomers'):
        systems, _ = run(tmp_path / 'run', 2, ligands = [ligand, '[C-:1]#[O+]', '[C-:1]#[O+]'],
                         CA = '[Ru+2]', regime = 'CA', num_confs = 1, max_embed_time = 1e-9)
    assert pool_at_once and systems['X']


# end of the processes

def start(tmp_path):
    '''Starts a long run in a process group of its own'''
    command = [sys.executable, '-m', 'mace', str(tmp_path), '--name', 'X', '--geom', 'OH',
               '--CA', '[Ru+2]', '--ligands'] + SNS + ['--num-confs', '500', '--rms-thresh', '0',
               '--cores', '2']
    return subprocess.Popen(command, cwd = ROOT, start_new_session = True, stdout = subprocess.PIPE,
                            stderr = subprocess.PIPE, universal_newlines = True)


def children(pid):
    '''Processes for the tasks of the given one'''
    # without -ww, the lines can be cut after 80 characters
    out = subprocess.run(['ps', '-A', '-ww', '-o', 'pid=,ppid=,args='], stdout = subprocess.PIPE,
                         universal_newlines = True).stdout
    rows = [line.split(None, 2) for line in out.splitlines()]
    return [int(row[0]) for row in rows if int(row[1]) == pid and 'spawn_main' in row[2]]


def is_running(pid):
    out = subprocess.run(['ps', '-o', 'stat=', '-p', str(pid)], stdout = subprocess.PIPE,
                         universal_newlines = True).stdout.strip()
    return bool(out) and not out.startswith('Z')


def wait_for(condition, seconds = 60):
    end = time.time() + seconds
    while not condition() and time.time() < end:
        time.sleep(0.1)
    return condition()


@pytest.mark.skipif(sys.platform == 'win32', reason = 'uses POSIX signals')
@pytest.mark.parametrize('how', ['Ctrl+C', 'process killed', 'main process killed'])
def test_clean_end(tmp_path, how):
    if how == 'main process killed' and sys.version_info < (3, 8):
        pytest.skip('needs multiprocessing.parent_process')
    process = start(tmp_path)
    try:
        assert wait_for(lambda: len(children(process.pid)) == 2)
        workers = children(process.pid)
        time.sleep(3) # they are at work
        if how == 'Ctrl+C':
            os.killpg(process.pid, signal.SIGINT)
        elif how == 'process killed':
            os.kill(workers[0], signal.SIGKILL)
        else:
            process.kill()
        _, err = process.communicate(timeout = 30)
        # Python 3.7 reports errors of its own threads in addition
        quiet = sys.version_info >= (3, 8)
        if how == 'Ctrl+C':
            assert process.returncode == 130
            assert err.startswith('Stopped.')
            assert err.count('\n') == 1 or not quiet
        elif how == 'process killed':
            assert process.returncode == 1
            assert 'ended unexpectedly' in err
            assert 'Traceback' not in err or not quiet
        assert wait_for(lambda: not any(is_running(pid) for pid in workers), 10)
    finally:
        try:
            os.killpg(process.pid, signal.SIGKILL)
        except ProcessLookupError:
            pass
