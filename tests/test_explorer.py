'''Tests of the campaign explorer (epic-mace-gui campaign.db): the data for
the page and the local server. Needs ase.'''

import json
import os
import re
import threading
from http.client import HTTPConnection
from urllib.parse import urlencode

import numpy as np
import pytest

pytest.importorskip('ase')
from ase.calculators.calculator import Calculator, all_changes

from mace import _db
from mace.gui import _driver, _server
from mace.gui import __main__ as gui_main
from mace.gui._campaign import Campaign, RequestError


class Spring(Calculator):
    '''Moves every atom a little; the energy depends on the start'''
    name = 'spring'
    implemented_properties = ['energy', 'forces']

    def calculate(self, atoms = None, properties = ('energy',), system_changes = all_changes):
        super().calculate(atoms, properties, system_changes)
        pos = atoms.get_positions()
        if not hasattr(self, 'ref') or self.ref.shape != pos.shape or abs(self.ref - pos).max() > 0.5:
            self.ref = pos + np.random.default_rng(0).normal(0.0, 0.05, pos.shape)
        d = pos - self.ref
        self.results = {'energy': 2.5*float((d**2).sum()) + 0.01*float(np.linalg.norm(self.ref[0] - self.ref[-1])),
                        'forces': -5.0*d}


def run(path, **settings):
    # equal conformers are kept, so that their number is known
    _driver.RunJob(dict({'geom': 'OH', 'num_confs': 2, 'rms_thresh': 0, 'db': path}, **settings),
                   os.path.dirname(path))


@pytest.fixture(scope = 'module')
def path(tmp_path_factory):
    '''Database with two complexes; the first one is optimized'''
    path = str(tmp_path_factory.mktemp('explorer') / 'camp.db')
    run(path, name = 'Co', ligands = ['[NH2:1]CC[NH2:1]']*2 + ['[Cl-:1]']*2, CA = '[Co+3]')
    _db.OptimizeDatabase(path, calculator = Spring())
    run(path, name = 'Pt', geom = 'SP', ligands = ['[NH3:1]']*2 + ['[Cl-:1]']*2, CA = '[Pt+2]')
    return path


@pytest.fixture(scope = 'module')
def server(path):
    server = _server.MakeServer(path, 0)
    thread = threading.Thread(target = server.serve_forever, daemon = True)
    thread.start()
    yield server
    server.shutdown()
    server.server_close()


def get(server, path, params = None, host = None):
    port = server.server_address[1]
    connection = HTTPConnection('127.0.0.1', port, timeout = 60)
    connection.request('GET', path + ('?' + urlencode(params) if params else ''),
                       headers = {'Host': host or f'localhost:{port}'})
    response = connection.getresponse()
    body = response.read()
    connection.close()
    return response.status, body


def entries(system, uff):
    return next(level for level in system['levels'] if (level['key'] == 'UFF') == uff)['entries']


def test_system(path):
    campaign = Campaign(path)
    assert {item['name']: (item['isomers'], item['optimized'] > 0)
            for item in campaign.Overview()['systems']} == {'Co': (2, True), 'Pt': (2, False)}
    system = campaign.System('Co')
    assert system['charge'] == [1] and system['multiplicity'] == [1]
    assert sorted(item['iupac'] for item in system['isomers']) == ["OC-6-12'", "OC-6-2'2-A"]
    assert all(item['svg'].startswith('<svg') for item in system['isomers'])
    for uff in (True, False):
        dE = [item['dE'] for item in entries(system, uff)]
        assert min(dE) == 0 and len(dE) == 4
    assert {item['start_id'] for item in entries(system, False)} == {item['id'] for item in entries(system, True)}
    with pytest.raises(RequestError):
        campaign.System('Fe')


def test_compare(path):
    campaign = Campaign(path)
    system = campaign.System('Co')
    generated, optimized = entries(system, True), entries(system, False)
    a, b = optimized[0], next(item for item in optimized if item['iso'] != optimized[0]['iso'])
    res = campaign.Compare([a['id'], b['id'], a['start_id']])
    A, B, S = res['structures']
    assert B['dE'] == pytest.approx(b['dE'] - a['dE'], abs = 1e-3)
    assert B['fit']['rmsd'] > 0.5 > S['fit']['rmsd'] > 0.01
    # UFF and another method
    assert S['dE'] is None and S['dE_reason'] == 'different methods'
    assert S['fit']['rmsd'] == pytest.approx(
        campaign.Compare([a['start_id'], a['id']])['structures'][1]['fit']['rmsd'], abs = 1e-3)
    assert np.allclose(A['atoms'][A['metal']][1:], 0)
    assert len(res['distances']) == 6 and all(len(item['values']) == 3 for item in res['distances'])
    # the numbers do not depend on the picture
    other = campaign.Compare([a['id'], b['id']], 'sphere')['structures'][1]['fit']
    assert other['rmsd'] == B['fit']['rmsd'] and other['rmsd_sphere'] == B['fit']['rmsd_sphere']
    # hydrogens of the amines are not hidden
    assert len(A['minor']) == 8
    # another complex: no overlay, but both structures are there
    pt = entries(campaign.System('Pt'), True)[0]
    P = campaign.Compare([a['start_id'], pt['id']])['structures'][1]
    assert 'donor' in P['error'] and 'fit' not in P and P['dE_reason'] == 'different composition'
    for ids in ([], [a['id']]*2, [1, 2, 3, 4, 5], [10**6]):
        with pytest.raises(RequestError):
            campaign.Compare(ids)


def test_orientation(path):
    '''The picture does not turn over when the reference is changed'''
    campaign = Campaign(path)
    a, b = [item['id'] for item in entries(campaign.System('Co'), True)][::3][:2]
    xyz = lambda item: np.array([atom[1:] for atom in item['atoms']])
    first = campaign.Compare([a, b])['structures']
    second = campaign.Compare([b, a], frame = a)['structures']
    assert np.allclose(xyz(first[0]), xyz(second[1]), atol = 1e-3)
    assert np.allclose(xyz(first[1]), xyz(second[0]), atol = 1e-3)

def test_three_atoms(path, server):
    campaign = Campaign(path)
    ids = [item['id'] for item in entries(campaign.System('Co'), False)][:3]
    A, B = campaign.Compare(ids[:2])['structures']
    # the metal, a nitrogen atom and its carbon atom
    symbols, bonds = [atom[0] for atom in A['atoms']], [set(bond) for bond in A['bonds']]
    N = next(i for i in A['donors'] if symbols[i] == 'N')
    atoms = [A['metal'], N, next(i for i, symbol in enumerate(symbols) if symbol == 'C' and {i, N} in bonds)]
    text = {'ids': ','.join(map(str, ids)), 'fit': 'atoms', 'atoms': f'{ids[0]}:' + '.'.join(map(str, atoms))}
    status, body = get(server, '/api/compare', text)
    items = json.loads(body)['structures']
    assert status == 200 and items[0]['selected'] == atoms and 'selected_rmsd' not in items[0]
    for item in items[1:]:
        assert len(item['selected']) == 3 and item['selected_error'] is None
        P, Q = [np.array([S['atoms'][i][1:] for i in S['selected']]) for S in (items[0], item)]
        assert np.sqrt(((P - Q)**2).sum(axis = 1).mean()) == pytest.approx(item['selected_rmsd'], abs = 1e-3)
    # the numbers in the table do not depend on the picture
    assert items[1]['fit']['rmsd'] == pytest.approx(B['fit']['rmsd'])
    # own atoms of the second structure, another reference and view
    own = [items[1]['selected'][k] for k in (1, 0, 2)]
    res = campaign.Compare(ids[::-1], 'atoms', frame = ids[0], atoms = {ids[0]: atoms, ids[1]: own})['structures']
    assert {item['id']: item['selected'] for item in res}[ids[1]] == own
    # atoms that define no orientation
    res = campaign.Compare(ids[:2], 'atoms', atoms = {ids[0]: [0, 0, 1]})['structures']
    assert res[0]['selected'] is None and res[0]['selected_error']
    for bad in ('x', '1:a.b.c', '', '999999:0.1.2'):
        assert get(server, '/api/compare', dict(text, atoms = bad))[0] == 400


def test_orientation_label(tmp_path):
    '''Stereomers with the same IUPAC descriptor get different names'''
    path = str(tmp_path / 'ru.db')
    run(path, name = 'Ru', ligands = ['C[P:1](C)CC[NH:1]CC[P:1](C)C', '[C-:1]#[O+]', '[Cl-:1]', '[H-:1]'],
        CA = '[Ru+2]', num_confs = 1, regime = 'all')
    campaign = Campaign(path)
    isomers = campaign.System('Ru')['isomers']
    names = {item['iso']: (item['iupac'], item['orientation']) for item in isomers}
    assert len(names) == 12 and len(set(names.values())) == 12 and len({name[0] for name in names.values()}) == 6
    item = entries(campaign.System('Ru'), True)[0]
    assert campaign.Compare([item['id']])['structures'][0]['orientation'] == names[item['iso']][1]


def test_server(server, path):
    status, body = get(server, '/')
    assert status == 200
    # everything that the page needs comes from the server itself
    for name in re.findall(r'(?:src|href)="([^"]+)"', body.decode()):
        assert name == 'data:,' or get(server, '/' + name)[0] == 200
    assert b'http' not in body
    status, body = get(server, '/api/overview')
    version = json.loads(body)['version']
    assert status == 200 and json.loads(get(server, '/api/version')[1])['version'] == version
    ids = [item['id'] for item in entries(json.loads(get(server, '/api/system', {'name': 'Co'})[1]), True)]
    status, body = get(server, '/api/compare', {'ids': f'{ids[0]},{ids[-1]}', 'fit': 'part', 'mirror': 1})
    assert status == 200 and len(json.loads(body)['structures']) == 2
    for params in ({'ids': 'x'}, {'ids': ''}, {'ids': 1, 'fit': 'x'}, {'ids': 1, 'frame': 'x'}):
        assert get(server, '/api/compare', params)[0] == 400
    assert get(server, '/../_server.py')[0] == 404
    assert get(server, '/app.js', host = 'example.com')[0] == 403
    assert get(server, '/api/overview', host = 'example.com:80')[0] == 403


def test_read_only(path):
    before = open(path, 'rb').read()
    campaign = Campaign(path)
    campaign.Overview()
    campaign.Compare([item['id'] for item in entries(campaign.System('Co'), True)][:2])
    assert open(path, 'rb').read() == before


def test_command(path, monkeypatch, capsys):
    '''A database on the command line starts the explorer'''
    started = []
    monkeypatch.setattr(_server.ThreadingHTTPServer, 'serve_forever', lambda self: started.append(self.campaign.path))
    monkeypatch.setattr('sys.argv', ['epic-mace-gui', path, '--no-browser', '--port', '0'])
    gui_main.main()
    assert started == [os.path.abspath(path)] and 'http://localhost:' in capsys.readouterr().out
    monkeypatch.setattr('sys.argv', ['epic-mace-gui', path + '.missing.db', '--no-browser'])
    with pytest.raises(SystemExit):
        gui_main.main()
    assert 'does not exist' in capsys.readouterr().err


def test_second_server_takes_another_port(path):
    '''Otherwise the browser would show the database of the first one'''
    first = _server.MakeServer(path, 0)
    try:
        port = first.server_address[1]
        second = _server.MakeServer(path, port)
        assert second.server_address[1] != port
        second.server_close()
    finally:
        first.server_close()
