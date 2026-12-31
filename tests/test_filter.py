'''Tests of the selection of conformers (mace/_filter.py) and of what the database
does with it'''

import sys

import numpy as np
import pytest

import mace
from mace import _filter
from mace._compare import ConformerComparison


def amines(n = 8):
    X = mace.ComplexFromLigands(['CCC[NH2:1]']*2 + ['[Cl-:1]']*2, '[Pd+2]', 'SP').GetStereomers('CA')[0]
    X.AddConformers(n, rmsThresh = 0.1, randomSeed = 5)
    X.OrderConfsByEnergy()
    return X


def selected(result):
    return [i for i, reason in enumerate(result[0]) if reason is None]


def test_order():
    x = np.array([0.0, 0.2, 1.0, 3.0, 2.9])
    D = abs(x[:, None] - x)
    # the farthest one from all that are selected already
    assert _filter._Order(D, np.zeros(5)) == [0, 3, 2, 1, 4]
    # of two similar ones, the lower one
    assert _filter._Order(D, [0, 0, 0, 9, 0])[:3] == [0, 4, 2]
    # the energy has little weight: a different conformer is not lost
    assert _filter._Order(D, [0, 1, 2, 9, 9])[1] == 3


def test_every_conformer_left_out_has_a_selected_neighbor():
    X = amines(12)
    n = X.GetNumConformers()
    # the energy order is not the one of the numbers
    E = [float((7*i) % n) for i in range(n)]
    compare = ConformerComparison(X)
    for rmsd in (0.3, 0.8):
        out, ranked, _ = _filter.FilterConformers(X, E, window = None, rmsd = rmsd)
        kept = selected((out,))
        assert ranked == [] and int(np.argmin(E)) in kept
        for i, reason in enumerate(out):
            if reason is None:
                assert all(compare.RMSD(i, j) >= rmsd - 1e-6 for j in kept if j != i)
            else:
                name, j = reason
                assert name == 'duplicate' and out[j] is None
                assert compare.RMSD(j, i) < rmsd and E[j] <= E[i]


def test_window_and_maximum():
    X = amines(12)
    E = [X.GetConfEnergy(i) for i in range(X.GetNumConformers())]
    out = _filter.FilterConformers(X, E, window = 1.0)[0]
    assert all((reason == ('energy', None)) == (E[i] - min(E) > 1.0) for i, reason in enumerate(out))
    # no limit by default: energies of cheap methods do not follow DFT
    high = [E[i] + 100*i for i in range(len(E))]
    assert not any(reason and reason[0] == 'energy' for reason in _filter.FilterConformers(X, high)[0])
    full = len(selected(_filter.FilterConformers(X, E)))
    assert full > 4
    compare, before = ConformerComparison(X), []
    for n in (1, 3, full - 1, full):
        out, ranked, farthest = _filter.FilterConformers(X, E, maximum = n)
        kept = selected((out,))
        assert sorted(ranked[:n]) == kept and len(kept) == n and ranked[0] == int(np.argmin(E))
        # a longer selection contains the shorter one
        assert set(before) <= set(kept)
        before = kept
        similar = [(i, reason[1]) for i, reason in enumerate(out) if reason and reason[0] == 'similar']
        assert len(similar) == full - n and all(out[j] is None for i, j in similar)
        assert farthest == pytest.approx(max([compare.RMSD(j, i) for i, j in similar], default = 0), abs = 1e-6)
        assert all(reason is None or out[reason[1]] is None for reason in out)
    assert len(selected(_filter.FilterConformers(X, E, maximum = 0.5))) == int(np.ceil(full/2))
    assert len(selected(_filter.FilterConformers(X, E, maximum = 1.0))) == full
    for wrong in (0, 1.5):
        with pytest.raises(ValueError):
            _filter.FilterConformers(X, E, maximum = wrong)


@pytest.fixture
def campaign(tmp_path):
    pytest.importorskip('ase')
    from mace.gui import _driver
    path = str(tmp_path / 'camp.db')
    _driver.RunJob({'name': 'Pd', 'geom': 'SP', 'ligands': ['CCC[NH2:1]']*2 + ['[Cl-:1]']*2, 'CA': '[Pd+2]',
                    'num_confs': 5, 'db': path}, str(tmp_path))
    return path


def test_marks_in_the_database(campaign, monkeypatch, capsys):
    from ase.db import connect
    from mace import _cli_db, _db
    from mace.gui import _campaign
    db = connect(campaign)

    def call(*args):
        monkeypatch.setattr(sys, 'argv', ['epic-mace-db', *args])
        _cli_db.main()
        return capsys.readouterr().out

    def lowest(rows):
        return min(rows, key = lambda row: row.E_UFF).id

    n = db.count(kind = 'conformer')
    text = call('filter', campaign, '--model', 'UFF', '--max', '2')
    assert 'total' in text and 'WARNING' not in text
    for iso in (0, 1):
        rows = list(db.select(kind = 'conformer', iso = iso))
        kept = [row.id for row in rows if row.selected]
        assert 1 <= len(kept) <= 2 and lowest(rows) in kept
        assert sorted(row.priority for row in rows if 'priority' in row)[:len(kept)] == list(range(1, len(kept) + 1))
        for row in rows:
            assert row.selected == ('left_out' not in row) == (row.get('priority', 99) <= 2)
            if row.get('similar_to'):
                assert row.similar_to in kept
    level, = _campaign.Campaign(campaign).System('Pd')['levels']
    assert sum(item['left_out'] is None for item in level['entries']) == db.count(selected = True)
    # a limit of the energy of UFF is possible, with a warning
    text = call('filter', campaign, '--model', 'UFF', '--ewin', '0')
    assert 'WARNING' in text and db.count(selected = True) == 2
    # a new run replaces the marks, nothing is deleted
    call('filter', campaign, '--model', 'UFF', '--rmsd', '0.0001')
    assert db.count(selected = True) == db.count(kind = 'conformer') == n
    assert not any('left_out' in row or 'similar_to' in row or 'priority' in row for row in db.select())
    # the complex can still be restored
    assert _db.ComplexFromRow(db.get(selected = True, iso = 0, conf = 0)).GetNumConformers() == 1
    with pytest.raises(SystemExit):
        call('filter', campaign)
    assert '--model: UFF' in capsys.readouterr().err
    with pytest.raises(SystemExit):
        call('filter', campaign, '--model', 'UFF', '--max', '0')
    call('filter', campaign, '--model', 'UFF', '--max', '50%')
    assert 2 <= db.count(selected = True) < n


def test_optimize_from_filtered_structures(campaign):
    '''Cheap method for all, filter, better method for the selected ones'''
    from ase.db import connect
    from mace import _db
    from tests.test_db import Spring

    class Cheap(Spring):
        name = 'cheap'

    class Better(Spring):
        name = 'better'

    db = connect(campaign)
    _db.OptimizeDatabase(campaign, calculator = Cheap(), task = 'test')
    counts = _db.FilterDatabase(campaign, 'cheap', maximum = 2)
    assert counts['selected'] >= 2
    kept = {row.id: row for row in db.select(kind = 'optimized', model = 'cheap', selected = True)}
    done = _db.OptimizeDatabase(campaign, 'selected=True', calculator = Better(), task = 'test', source = 'cheap')
    assert done['done'] == len(kept) == counts['selected']
    for row in db.select(kind = 'optimized', model = 'better'):
        start = kept[row.start_id]
        assert (row.iso, row.conf) == (start.iso, start.conf)
        assert 'selected' not in row and 'priority' not in row
    # nothing is done twice; --lowest takes the energy of the model
    assert _db.OptimizeDatabase(campaign, 'selected=True', calculator = Better(), task = 'test',
                                source = 'cheap')['skipped'] == len(kept)
    rows = _db.SelectConformers(db, lowest = 1, source = 'cheap')
    for row in rows:
        assert row.energy == min(r.energy for r in db.select(kind = 'optimized', model = 'cheap', iso = row.iso))
    # a structure that lost a donor atom is not a starting point
    db.update(rows[0].id, n_lost_donors = 1)
    assert rows[0].id not in [row.id for row in _db.SelectConformers(db, source = 'cheap')]
    _db.FilterDatabase(campaign, 'cheap')
    assert db.get(id = rows[0].id).left_out == 'changed or not converged'
