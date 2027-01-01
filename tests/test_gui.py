'''Smoke test of the Streamlit GUI (mace/gui/app.py) with
streamlit.testing; the UMA calculator is replaced by a harmonic one.
Needs streamlit, py3Dmol and ase.'''

import os

import pytest

pytest.importorskip('streamlit')
pytest.importorskip('py3Dmol')
pytest.importorskip('ase')
from streamlit.testing.v1 import AppTest

from mace import _parallel, _uma
from tests.test_uma import Harmonic, noise

APP = os.path.join(os.path.dirname(__file__), '..', 'mace', 'gui', 'app.py')


def test_gui_run_and_uma(monkeypatch):
    monkeypatch.setattr(_uma, 'Available', lambda: (True, ''))
    monkeypatch.setattr(_uma, 'GetUMACalculator', lambda *a, **k: Harmonic(shift = noise(3)))
    at = AppTest.from_file(APP, default_timeout = 300)
    at.run()
    assert not at.exception
    at.selectbox(key = 'example').set_value('[Co(en)2Cl2]+, OH, from ligands').run()
    assert at.text_input(key = 'in_CA').value == '[Co+3]'
    next(b for b in at.button if b.label == 'Run epic-mace').click().run()
    assert not at.exception and not at.error
    assert [t.label for t in at.tabs] == ['Stereomers', '3D structures',
                                          'UMA optimization', 'Files and log']
    table = at.dataframe[0].value
    assert len(table) == 2 and set(table['iupac']) == {"OC-6-2'2-A", "OC-6-12'"}
    # UMA for the lowest conformer of each stereomer
    at.selectbox(key = 'u_sys')   # the picker exists
    scope = next(s for s in at.selectbox if s.label == 'Conformers')
    scope.set_value('lowest').run()
    next(b for b in at.button if b.label == 'Optimize with UMA').click().run()
    assert not at.exception and not at.error
    uma = at.dataframe[1].value
    assert len(uma) == 2 and uma['converged'].all() and uma['iupac_verified'].all()
    assert at.session_state.job.uma[0]['charge'] == 1
    assert (uma['shape_check'] == 'kept').all() and not at.warning


def test_gui_warns_about_changed_geometry(monkeypatch):
    def pull(ref):
        # moves output atom 1 (a donor) away from the metal (atom 0)
        shift = 0 * ref
        shift[1] = ref[1] - ref[0]
        return shift
    monkeypatch.setattr(_uma, 'Available', lambda: (True, ''))
    monkeypatch.setattr(_uma, 'GetUMACalculator', lambda *a, **k: Harmonic(shift = pull))
    at = AppTest.from_file(APP, default_timeout = 300)
    at.run()
    at.selectbox(key = 'example').set_value('[Co(NH3)4Cl2]+, OH').run()
    next(b for b in at.button if b.label == 'Run epic-mace').click().run()
    next(b for b in at.button if b.label == 'Optimize with UMA').click().run()
    assert not at.exception and not at.error
    assert 'donor lost (OC-6 to vOC-5)' in at.warning[0].value


def test_gui_input_error():
    at = AppTest.from_file(APP, default_timeout = 120)
    at.run()
    at.text_area(key = 'in_complex').set_value('C1CC').run()
    next(b for b in at.button if b.label == 'Run epic-mace').click().run()
    assert not at.exception
    assert 'unreadable SMILES' in at.error[0].value


from tests.test_chemdraft import fake_chemdraft  # noqa: F401 (fixture)


def test_gui_chemdraft_drawings(fake_chemdraft):   # noqa: F811
    at = AppTest.from_file(APP, default_timeout = 300)
    at.run()
    assert at.text_input(key = 'chemdraft_dir').value == str(fake_chemdraft)
    at.selectbox(key = 'example').set_value('[Co(NH3)4Cl2]+, OH').run()
    next(b for b in at.button if b.label == 'Run epic-mace').click().run()
    next(b for b in at.button if b.label == '2D drawings with ChemDraft').click().run()
    assert not at.exception and not at.error
    assert len(at.session_state.job.drawings) == 2
    assert sum('data:image/svg+xml;base64' in m.value for m in at.markdown) == 2
    assert any(b.label.startswith('Download CDXML') for b in at.get('download_button'))


def test_gui_on_several_cores(monkeypatch):
    # the processes must not run the page, which is the main module here
    tasks = []
    submit = _parallel._Pool.Submit
    monkeypatch.setattr(_parallel, 'InlineTime', -1)
    monkeypatch.setattr(_parallel, 'CountCores', lambda: 2)
    monkeypatch.setattr(_parallel._Pool, 'Submit',
                        lambda self, *args: tasks.append(args) or submit(self, *args))
    at = AppTest.from_file(APP, default_timeout = 300)
    at.run()
    at.selectbox(key = 'example').set_value('[Co(en)2Cl2]+, OH, from ligands').run()
    assert next(n for n in at.number_input if n.label == 'CPU cores').value == 2
    next(b for b in at.button if b.label == 'Run epic-mace').click().run()
    assert not at.exception and not at.error
    assert tasks and len(at.dataframe[0].value) == 2
