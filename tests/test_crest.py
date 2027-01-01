'''Tests of the search for conformers with CREST (mace/_crest.py). The program
is replaced by a script that writes structures given in advance. Need ase.'''

import os
import stat
import sys
from copy import deepcopy

import numpy as np
import pytest

ase = pytest.importorskip('ase')
from ase.calculators.calculator import Calculator, all_changes
from ase.db import connect

import mace
from mace import _cli_db, _crest, _db, _uma
from mace.gui import _campaign, _driver

pytestmark = pytest.mark.skipif(os.name != 'posix', reason = 'CREST does not exist for Windows')


class Flat(Calculator):
    '''No forces: every structure is a minimum. The energy tells them apart'''
    name = 'GFN2-xTB'
    implemented_properties = ['energy', 'forces']

    def calculate(self, atoms = None, properties = ('energy',), system_changes = all_changes):
        super().calculate(atoms, properties, system_changes)
        self.results = {'energy': -float(atoms.get_all_distances().sum())/1000,
                        'forces': np.zeros((len(atoms), 3))}


Script = '''#!{python}
import os, shutil, sys, time
if '--version' in sys.argv:
    print(' Version 3.0.2, test')
    sys.exit()
here = os.path.dirname(os.path.abspath(__file__))
with open(os.path.join(here, 'calls'), 'a') as outf:
    outf.write(' '.join(sys.argv[1:]) + '\\n')
if os.path.exists('restraints.inp'):
    shutil.copy('restraints.inp', here)
if os.path.exists(os.path.join(here, 'fail')):
    print('error: it does not work')
    sys.exit(1)
if os.path.exists(os.path.join(here, 'wait')):
    time.sleep(60)
shutil.copy(os.path.join(here, 'frames.xyz'), 'crest_conformers.xyz')
'''


@pytest.fixture
def crest(tmp_path, monkeypatch):
    '''Directory with the program; frames.xyz are the structures it finds'''
    folder = tmp_path / 'bin'
    folder.mkdir()
    program = folder / 'crest'
    program.write_text(Script.format(python = sys.executable))
    program.chmod(program.stat().st_mode | stat.S_IXUSR)
    monkeypatch.setenv('PATH', str(folder) + os.pathsep + os.environ['PATH'])
    get = _uma.GetCalculator
    monkeypatch.setattr(_uma, 'GetCalculator', lambda model, *args:
                        (Flat(), model, 'xtb') if model == 'GFN2-xTB' else get(model, *args))
    return folder


def write_frames(folder, X, ids):
    '''CREST finds these conformers of X'''
    with open(str(folder / 'frames.xyz'), 'w') as outf:
        for i in ids:
            atoms, _ = _uma.ConformerToAtoms(X, i)
            outf.write(f'{len(atoms)}\n  -12.5\n')
            for symbol, xyz in zip(atoms.get_chemical_symbols(), atoms.get_positions()):
                outf.write('{} {:.6f} {:.6f} {:.6f}\n'.format(symbol, *xyz))


def amine_complex(n, seed = 1):
    X = mace.ComplexFromLigands(['CCC[NH2:1]']*2 + ['[Cl-:1]']*2, '[Pd+2]', 'SP').GetStereomers('CA')[0]
    X.AddConformers(5*n, rmsThresh = 0.5, randomSeed = seed)
    for i in range(n, X.GetNumConformers()):
        X.RemoveConformer(i)
    assert X.GetNumConformers() == n
    return X


def test_program_is_checked(tmp_path, crest):
    path, version = _crest.FindCREST()
    assert path == str(crest / 'crest') and version == '3.0.2'
    with pytest.raises(_crest.CRESTError, match = 'conda-forge crest'):
        _crest.FindCREST(str(tmp_path / 'nothing'))
    with pytest.raises(_crest.CRESTError, match = 'not CREST'):
        _crest.FindCREST('true')


def test_search_removes_known_and_equal_structures(crest):
    X = amine_complex(4)
    write_frames(crest, X, [1, 1, 2, 3])
    results, counts = _crest.SearchConformers(X, 0, effort = 'quick', window = 4, threads = 3, known = [(X, 2)])
    # the starting structure is a result, too
    assert counts == {'found': 4, 'duplicates': 1, 'known': 1}
    E = [res['E'] for res in results]
    assert len(E) == 3 and E == sorted(E)
    call = (crest / 'calls').read_text()
    assert '--gfn2 --chrg 0 --uhf 0 --quick --ewin 4 -T 3' in call
    # Pd and its four donor atoms are held
    lines = (crest / 'restraints.inp').read_text().splitlines()
    assert sum('distance' in line for line in lines) == 10
    assert X.GetNumConformers() == 4
    _crest.SearchConformers(X, 0, hold = False)
    assert '--cinp' not in (crest / 'calls').read_text().splitlines()[-1]


def ligands(X):
    '''Atoms of each ligand'''
    from rdkit import Chem
    mol = Chem.RWMol(X.mol3D)
    for i in X._DAs:
        mol.RemoveBond(i, X._idx_CA)
    return Chem.GetMolFrags(mol)


def test_other_stereomers_are_not_conformers():
    # no symmetry: conformers cannot differ in the numbers of equivalent atoms
    Xs = mace.ComplexFromLigands(['C(C)[NH:1]CC[NH2:1]', '[Cl-:1]', '[Br-:1]', '[OH2:1]', '[NH3:1]'],
                                 '[Co+3]', 'OH').GetStereomers('all')[:4]
    for X in Xs:
        X.AddConformers(4, randomSeed = 1)
    found = [X for X in Xs if X.GetNumConformers() >= 2]
    assert len(found) >= 2
    assert [X.mol3D.GetAtomWithIdx(i).GetSymbol() for i, _ in _crest._Configurations(found[0])] == ['N']
    for X in found:
        # other conformers of the stereomer
        for i in range(1, X.GetNumConformers()):
            Y = deepcopy(X)
            _uma._SetPositions(Y, 0, dict(enumerate(X.mol3D.GetConformer(i).GetPositions())))
            assert _crest.SameStereomer(X, Y) is None
    X = found[0]
    # mirror image; another stereomer in the same numbering
    Y = deepcopy(X)
    P = X.mol3D.GetConformer(0).GetPositions()
    _uma._SetPositions(Y, 0, dict(enumerate(P*[-1, 1, 1])))
    assert _crest.SameStereomer(X, Y) is not None
    for Z in found[1:]:
        _uma._SetPositions(Y, 0, dict(enumerate(Z.mol3D.GetConformer(0).GetPositions())))
        assert _crest.SameStereomer(X, Y) is not None
    # a donor atom without the metal, a broken bond
    metal = X._idx_CA
    for i, text in ((X._DAs and list(X._DAs)[0], 'donor atom lost'),
                    (next(b.GetEndAtomIdx() for b in X.mol3D.GetBonds()
                          if metal not in (b.GetBeginAtomIdx(), b.GetEndAtomIdx())
                          and b.GetEndAtom().GetAtomicNum() == 1), 'bond broken')):
        Q, Y = P.copy(), deepcopy(X)
        Q[i] = P[metal] + 3*(P[i] - P[metal])
        _uma._SetPositions(Y, 0, dict(enumerate(Q)))
        assert _crest.SameStereomer(X, Y) == text


def test_equal_donor_atoms_can_change_their_places():
    def moved(X, P):
        Y = deepcopy(X)
        _uma._SetPositions(Y, 0, dict(enumerate(P)))
        return Y

    def rotated(X, P, atoms, axis):
        '''Atoms turned by 180 degrees around an axis through the metal'''
        u = axis/np.linalg.norm(axis)
        R, Q = P[atoms] - P[X._idx_CA], P.copy()
        Q[atoms] = 2*np.outer(R @ u, u) - R + P[X._idx_CA]
        return Q

    # norbornadiene turns around: P and C=C are in trans positions in another way
    nbd = 'C1C2[CH]3[CH]([*:1]3)C1[CH]1[CH]2[*:1]1'
    X = mace.ComplexFromLigands(['C[P:1](C)CC[P:1](C)C', nbd], '[Rh+]', 'SP').GetStereomers('CA')[0]
    X.AddConformer(randomSeed = 1)
    P = X.mol3D.GetConformer(0).GetPositions()
    double = sorted(X._haptic_DAs)
    ligand = next(sorted(part) for part in ligands(X) if double[0] in part)
    Q = rotated(X, P, ligand, P[double].mean(axis = 0) - P[X._idx_CA])
    assert np.linalg.norm(Q[double[0]] - P[double[1]]) < 0.5
    assert _crest._StereoDifference(P, Q, X._idx_CA, sorted(X._DAs), []) is not None
    assert _crest.SameStereomer(X, moved(X, Q)) is None

    # cis and trans, and the two mirror images of cis, stay different
    Xs = mace.ComplexFromLigands(['[NH2:1]CC[NH2:1]']*2 + ['[Cl-:1]']*2, '[Co+3]', 'OH').GetStereomers('CA', dropEnantiomers = False)
    assert len(Xs) == 3
    for X in Xs:
        X.AddConformer(randomSeed = 1)
    for X in Xs:
        for Z in Xs:
            Q = Z.mol3D.GetConformer(0).GetPositions()
            assert (_crest.SameStereomer(X, moved(X, Q)) is None) == (X is Z)
        # both chlorine atoms are equal
        Q = X.mol3D.GetConformer(0).GetPositions()
        chlorine = [a.GetIdx() for a in X.mol3D.GetAtoms() if a.GetSymbol() == 'Cl']
        Q[chlorine] = Q[chlorine[::-1]]
        assert _crest.SameStereomer(X, moved(X, Q)) is None


@pytest.fixture
def campaign(tmp_path, crest):
    '''Database with one complex; CREST finds two other conformers'''
    path = str(tmp_path / 'camp.db')
    _driver.RunJob({'name': 'Pd', 'geom': 'SP', 'ligands': ['CCC[NH2:1]']*2 + ['[Cl-:1]']*2, 'CA': '[Pd+2]',
                    'num_confs': 2, 'rms_thresh': 0.5, 'db': path}, str(tmp_path))
    row = connect(path).get(kind = 'conformer', iso = 0, conf = 0)
    X = _db.ComplexFromRow(row)
    X.AddConformers(4, clearConfs = False, rmsThresh = 0.5, randomSeed = 77)
    write_frames(crest, X, [i for i in (c.GetId() for c in X.mol3D.GetConformers()) if i][:2])
    return path


def test_results_in_the_database(campaign, tmp_path, monkeypatch, capsys):
    db = connect(campaign)
    old = max(row.conf for row in db.select(iso = 0))
    _db.OptimizeDatabase(campaign, 'iso=0', calculator = Flat(), task = 'xtb')
    counts = _db.SearchDatabase(campaign, 'iso=0', effort = 'mquick')
    new = list(db.select(source = 'crest'))
    assert counts['done'] == 1 and counts['new conformers'] == len(new) > 0
    search = db.get(kind = 'crest')
    assert (search.status, search.n_found, search.n_new, search.effort) == ('done', 2, len(new), 'mquick')
    # started from the lowest optimized structure
    start = db.get(id = search.start_id)
    assert start.kind == 'optimized' and start.energy == min(
        row.energy for row in db.select(kind = 'optimized') if 'start_id' in row)
    assert [row.conf for row in new] == [old + 1 + i for i in range(len(new))]
    for row in new:
        assert row.kind == 'optimized' and row.crest_id == search.id and 'start_id' not in row
        assert (row.name, row.iso, row.iupac, row.model) == ('Pd', 0, start.iupac, 'GFN2-xTB')
        assert np.allclose(_uma.ConformerToAtoms(_db.ComplexFromRow(row), row.conf)[0].get_positions(),
                           row.positions, atol = 1e-3)
    # not repeated, and other settings make another search that finds nothing new
    assert _db.SearchDatabase(campaign, 'iso=0', effort = 'mquick')['skipped'] == 1
    counts = _db.SearchDatabase(campaign, 'iso=0', effort = 'quick')
    assert (counts['done'], counts['new conformers']) == (1, 0)
    # overview, page and export
    item, = _db.Overview(campaign)
    assert item['from CREST'] == len(new)
    levels = {level['label'].split(',')[0]: level for level in _campaign.Campaign(campaign).System('Pd')['levels']}
    assert [e['source'] for e in levels['GFN2-xTB']['entries']].count('crest') == len(new)
    out = tmp_path / 'out'
    out.mkdir()
    _, n = _db.ExportDatabase(campaign, str(out))
    assert n == len(list(db.select(kind = 'optimized')))


def test_failure_and_interruption(campaign, crest, monkeypatch, capsys):
    db = connect(campaign)

    def call(*args):
        monkeypatch.setattr(sys, 'argv', ['epic-mace-db', 'crest', campaign, '--select', 'iso=0', *args])
        _cli_db.main()
        return capsys.readouterr().out

    (crest / 'fail').write_text('')
    assert '1 failed' in call()
    row = db.get(kind = 'crest')
    assert row.status == 'failed' and 'it does not work' in row.error
    (crest / 'fail').unlink()
    assert '--retry' in call()
    # Ctrl-C stops the program and frees the stereomer
    (crest / 'wait').write_text('')

    def interrupt():
        if len((crest / 'calls').read_text().splitlines()) > 1:
            raise KeyboardInterrupt
    with monkeypatch.context() as context:
        context.setattr(_db, '_Heartbeat', lambda *args: interrupt)
        with pytest.raises(KeyboardInterrupt):
            _db.SearchDatabase(campaign, 'iso=0', retry = True)
    assert db.get(kind = 'crest').status == 'interrupted' and db.count(source = 'crest') == 0
    (crest / 'wait').unlink()
    assert '1 done' in call()
    row = db.get(kind = 'crest')
    assert row.status == 'done' and 'error' not in row


@pytest.mark.parametrize('args, text', [
    (['--model', 'uma-s-1p2p1'], 'GFN2-xTB'), (['--ewin', '0'], '--ewin'), (['--threads', '0'], '--threads'),
    (['--crest', '/no/crest'], 'not found')])
def test_bad_options(campaign, monkeypatch, capsys, args, text):
    monkeypatch.setattr(sys, 'argv', ['epic-mace-db', 'crest', campaign, *args])
    with pytest.raises(SystemExit):
        _cli_db.main()
    assert text in capsys.readouterr().err
    assert connect(campaign).count(kind = 'crest') == 0
