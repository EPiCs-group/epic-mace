'''Wrong input must give a clear error message, not a traceback from the
inside of the package or of RDKit.'''

import sys

import pytest

import mace
import mace.__main__ as cli
import mace._cli_quickstart as quickstart


LIGANDS = ['[NH3:1]', '[NH3:1]', '[Cl-:1]', '[Cl-:1]']


def run_cli(monkeypatch, capsys, argv):
    '''Runs the command line tool; returns exit status and stderr'''
    monkeypatch.setattr(sys, 'argv', ['epic-mace'] + [str(_) for _ in argv])
    with pytest.raises(SystemExit) as err:
        cli.main()
    
    return err.value.code, capsys.readouterr().err


# package

def test_unbonded_fragment_is_rejected():
    # the first ligand has no labelled donor atom and stays unbonded
    with pytest.raises(ValueError, match = 'not bonded to the central atom'):
        mace.ComplexFromLigands(['N'] + LIGANDS[1:], '[Pd+2]', 'SP')


def test_unbonded_fragment_in_complex_smiles_is_rejected():
    smiles = '[NH3:1]->[Pd+2](<-[NH3:2])(<-[Cl-:3])<-[Cl-:4].O'
    with pytest.raises(ValueError, match = 'not bonded to the central atom'):
        mace.Complex(smiles, 'SP')


@pytest.mark.parametrize('label', [5, 7])
def test_donor_label_above_number_of_positions(label):
    ligands = [f'[NH3:{label}]'] + LIGANDS[1:]
    with pytest.raises(ValueError, match = f'label {label} of a donor atom'):
        mace.ComplexFromLigands(ligands, '[Pd+2]', 'SP')


# command line

@pytest.mark.parametrize('text, message', [
    ('', 'Input file is empty'),
    ('- name\n- geom\n', 'Bad-formatted input file'),
])
def test_cli_bad_input_file(monkeypatch, tmp_path, capsys, text, message):
    path = tmp_path / 'input.yaml'
    path.write_text(text)
    code, err = run_cli(monkeypatch, capsys, ['--input', path])
    assert code == 1
    assert 'Input error' in err and message in err


def test_cli_input_file_without_out_dir(monkeypatch, tmp_path, capsys):
    path = tmp_path / 'input.yaml'
    path.write_text('name: x\ngeom: SP\nCA: "[Pd+2]"\nnum-confs: 1\n'
                    'ligands: ["[NH3:1]", "[NH3:1]", "[Cl-:1]", "[Cl-:1]"]\n')
    monkeypatch.chdir(tmp_path)
    monkeypatch.setattr(sys, 'argv', ['epic-mace', '--input', str(path)])
    cli.main()
    assert (tmp_path / 'x' / 'x_iso0.xyz').exists()


@pytest.mark.parametrize('ligands, CA, message', [
    (LIGANDS + ['[NH3:1]'], '[Pd+2]', 'number of donor atoms exceeds'),
    (['N'] + LIGANDS[1:], '[Pd+2]', 'not bonded to the central atom'),
    (['[NH3:7]'] + LIGANDS[1:], '[Pd+2]', 'label 7 of a donor atom'),
    (LIGANDS, '[Pd+2].[Pd+2]', 'CA must be SMILES of one atom'),
])
def test_cli_bad_structure(monkeypatch, tmp_path, capsys, ligands, CA, message):
    argv = [tmp_path, '--name', 'x', '--geom', 'SP', '--CA', CA,
            '--ligands'] + ligands
    code, err = run_cli(monkeypatch, capsys, argv)
    assert code == 1
    assert 'Input error' in err and message in err


SUBS_ARGS = ['--name', 'x', '--geom', 'SP', '--num-confs', '1', '--CA', '[Pd+2]', '--ligands',
             '[Cl-:1]', '[Cl-:1]', '[NH2:1][1*]', '[NH2:1][2*]']


@pytest.mark.parametrize('subs, args, message', [
    ('H: "[*][H]"\na/b: "[*]C"', ['--R1', 'a/b', '--R2', 'H'], 'must not contain slashes'),
    ('', ['--R1', 'H', '--R2', 'H'], 'Bad-formatted substituents file'),
    ('A: "[*]C"\nA_B: "[*]CC"\nC: "[*]F"\nB_C: "[*]O"',
     ['--R1', 'A', 'A_B', '--R2', 'C', 'B_C'], 'the same name x_A_B_C'),
    ('H: "[*][H]"\nNO: "[*]N=O"', ['--R1', 'H', '--R2', 'H'], 'in quotes'),
])
def test_cli_bad_substituents(monkeypatch, tmp_path, capsys, subs, args, message):
    path = tmp_path / 'subs.yaml'
    path.write_text(subs)
    code, err = run_cli(monkeypatch, capsys,
                        [tmp_path] + SUBS_ARGS + ['--substituents-file', path] + args)
    assert code == 1
    assert 'Input error' in err and message in err


def test_cli_substituents_without_out_dir(monkeypatch, tmp_path):
    # the first substituent was taken for the output directory
    (tmp_path / 'substituents.yaml').write_text('H: "[*][H]"\nMe: "[*]C"')
    monkeypatch.chdir(tmp_path)
    monkeypatch.setattr(sys, 'argv', ['epic-mace'] + SUBS_ARGS + ['--R1', 'H', 'Me', '--R2', 'H'])
    cli.main()
    assert (tmp_path / 'x_H_H').is_dir() and (tmp_path / 'x_Me_H').is_dir()


@pytest.mark.parametrize('args, message', [
    (['--e-rel-max', '0'], '--e-rel-max must be a positive'),
    (['--complex', '[NH3:1]->[Pd+2]'], 'Both --complex and'),
])
def test_cli_bad_options(monkeypatch, tmp_path, capsys, args, message):
    argv = [tmp_path, '--name', 'x', '--geom', 'SP', '--CA', '[Pd+2]',
            '--ligands'] + LIGANDS + args
    code, err = run_cli(monkeypatch, capsys, argv)
    assert code == 1
    assert message in err


def test_quickstart_does_not_overwrite_files(monkeypatch, tmp_path, capsys):
    def run(*args):
        monkeypatch.setattr(sys, 'argv', ['epic-mace-quickstart', str(tmp_path)] + list(args))
        quickstart.main()
    run()
    path = tmp_path / 'mace_input.yaml'
    text = path.read_text()
    path.write_text('mine')
    with pytest.raises(SystemExit):
        run()
    assert 'already exist' in capsys.readouterr().err and path.read_text() == 'mine'
    run('--force')
    assert path.read_text() == text


def test_cli_name_with_slash(monkeypatch, tmp_path, capsys):
    argv = [tmp_path, '--name', 'a/b', '--geom', 'SP', '--CA', '[Pd+2]',
            '--ligands'] + LIGANDS
    code, err = run_cli(monkeypatch, capsys, argv)
    assert code == 1
    assert '--name must not contain slashes' in err
