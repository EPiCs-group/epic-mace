'''Tests of the optimization with GFN2-xTB (mace/_xtb.py). Most of them need
ase and tblite.'''

import json
import sys

import numpy as np
import pytest

import mace
from mace import _cli_db, _db, _uma, _xtb


@pytest.mark.parametrize('text, name', [
    ('GFN2-xTB', 'GFN2-xTB'), ('gfn2', 'GFN2-xTB'), ('gfn2_xtb', 'GFN2-xTB'), ('gfn1-xtb', 'GFN1-xTB'),
    ('uma-s-1p2p1', None), ('xtb', None), ('/models/gfn2.pt', None)])
def test_model_names(text, name):
    assert _xtb.ModelName(text) == name


def test_without_tblite(monkeypatch):
    monkeypatch.setattr(_xtb, '_Calculators', {})
    monkeypatch.setitem(sys.modules, 'tblite.ase', None)
    with pytest.raises(_xtb.XTBError, match = 'epic-mace.xtb'):
        _uma.GetCalculator('gfn2')
    with pytest.raises(ValueError):
        _xtb.GetXTBCalculator('gfn3')


@pytest.fixture
def tblite():
    pytest.importorskip('ase')
    return pytest.importorskip('tblite.ase')


def aqua(metal):
    X = mace.ComplexFromLigands(['[OH2:1]']*6, metal, 'OH').GetStereomers('CA')[0]
    assert X.AddConformer(randomSeed = 1) == 0
    return X


def test_charge_and_multiplicity(tblite):
    '''One calculator for all complexes; results for another charge or spin
    in the same geometry are not mixed up'''
    X = aqua('[Fe+2]')
    calc, model, task = _uma.GetCalculator('gfn2')
    assert (model, task) == ('GFN2-xTB', 'xtb')
    for charge, multiplicity in ((2, 5), (2, 1), (3, 6), (2, 5)):
        atoms, _ = _uma.ConformerToAtoms(X, 0, charge, multiplicity)
        atoms.calc = calc
        ref = atoms.copy()
        ref.calc = tblite.TBLite(method = 'GFN2-xTB', charge = charge, multiplicity = multiplicity, verbosity = 0)
        assert atoms.get_potential_energy() == pytest.approx(ref.get_potential_energy(), abs = 1e-4)
        assert np.allclose(atoms.get_forces(), ref.get_forces(), atol = 1e-3)


def test_optimize_conformer(tblite):
    X = mace.ComplexFromLigands(['[NH3:1]']*2 + ['[Cl-:1]']*2, '[Pt+2]', 'SP').GetStereomers('CA')[0]
    X.AddConformer(randomSeed = 1)
    res = _uma.OptimizeConformer(X, 0, model = 'GFN2-xTB')
    assert res['converged'] and res['E'] < res['E_start'] and res['shape_check'] == 'kept'
    info = json.loads(res['xyz'].splitlines()[1])
    assert 'uma' not in info and info['xtb']['model'] == 'GFN2-xTB'


def test_database(tblite, tmp_path, monkeypatch, capsys):
    from mace.gui import _driver
    path = str(tmp_path / 'camp.db')
    _driver.RunJob({'name': 'Pt', 'geom': 'SP', 'ligands': ['[NH3:1]']*2 + ['[Cl-:1]']*2, 'CA': '[Pt+2]',
                    'num_confs': 1, 'db': path}, str(tmp_path))
    for text in ('2 done', '2 skipped'):
        # another spelling is the same method
        monkeypatch.setattr('sys.argv', ['epic-mace-db', 'optimize', path, '--model',
                                         'GFN2-xTB' if 'done' in text else 'gfn2'])
        _cli_db.main()
        assert text in capsys.readouterr().out
    done = list(_db.Connect(path).select(kind = 'optimized'))
    assert {(row.model, row.task, row.status) for row in done} == {('GFN2-xTB', 'xtb', 'done')}
    _db.ExportDatabase(path, str(tmp_path))
    assert (tmp_path / 'optimized' / 'Pt_iso0_conf0_GFN2-xTB.xyz').exists()


def test_file_labels():
    assert _db._FileLabel('uma-s-1p2p1') == 'uma-s-1p2p1'
    assert _db._FileLabel('/home/me/my model.pt') == 'my_model'
    assert _db._FileLabel('C:\\models\\a.pt') == 'a'
