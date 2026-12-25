"""Regression tests for defects that were found and fixed.

Each section states the defect it covers.
"""

import sys

import pytest
from rdkit import Chem

import mace
from mace import Complex
from mace.__main__ import prepare_complexes
import mace.__main__ as cli


CISPLATIN = '[NH3:1]->[Pt+2](<-[NH3:2])(<-[Cl-:3])<-[Cl-:4]'
BIPY_LIGANDS = ['[1*]C1=C[N:4]=C(C=C1)C1=[N:3]C=C([2*])C=C1', '[N:2]#CC', '[Cl-:1]']


def _conformer_counts(X):
    return (X.mol.GetNumConformers(), X.mol3D.GetNumConformers(),
            X.mol3Dx.GetNumConformers())


# --- conformer lists stay in step after a failed generation -------------

def test_failed_add_conformer_keeps_conformer_lists_in_step(monkeypatch):
    X = Complex(CISPLATIN, 'SP')
    assert X.AddConformer(randomSeed = 1) == 0
    assert _conformer_counts(X) == (1, 1, 1)
    # force every further attempt to fail the central-atom stereo check
    monkeypatch.setattr(X, '_CheckStereoCA', lambda confId: False)
    assert X.AddConformer(clearConfs = True, maxAttempts = 2, randomSeed = 2) == -1
    assert _conformer_counts(X) == (0, 0, 0)
    assert X.GetNumConformers() == 0


def test_failed_add_conformer_without_clearing_keeps_earlier_conformers(monkeypatch):
    X = Complex(CISPLATIN, 'SP')
    assert X.AddConformer(randomSeed = 1) == 0
    block = X.ToXYZBlock(0)
    monkeypatch.setattr(X, '_CheckStereoCA', lambda confId: False)
    assert X.AddConformer(clearConfs = False, maxAttempts = 2, randomSeed = 2) == -1
    assert _conformer_counts(X) == (1, 1, 1)
    assert X.ToXYZBlock(0) == block


# --- unreadable SMILES ---------------------------------------------------

@pytest.mark.parametrize('smiles', ['not a smiles', '[C:4]#[O]('])
def test_unreadable_smiles_raises_value_error(smiles):
    with pytest.raises(ValueError, match = 'Bad SMILES'):
        mace.MolFromSmiles(smiles)
    with pytest.raises(ValueError, match = 'Bad SMILES'):
        Complex(smiles, 'OH')


# --- E/Z stereo of a substituent ----------------------------------------

@pytest.mark.parametrize('sub, expected', [
    ('C/C=C/[*]', 'C/C=C/c1ccccc1'),
    ('C/C=C\\[*]', 'C/C=C\\c1ccccc1'),
    ('[*]/C=C/C', 'C/C=C/c1ccccc1'),
    ('[*]/C=C\\C', 'C/C=C\\c1ccccc1'),
])
def test_substituent_double_bond_stereo_is_kept(sub, expected):
    core = mace.MolFromSmiles('[1*]c1ccccc1')
    mol = mace.AddSubsToMol(core, {'R1': mace.MolFromSmiles(sub)})
    assert Chem.CanonSmiles(Chem.MolToSmiles(mol)) == Chem.CanonSmiles(expected)


@pytest.mark.parametrize('core, expected', [
    ('[1*]/C=C/C', 'C/C=C/c1ccccc1'),
    ('C/C=C\\[1*]', 'C/C=C\\c1ccccc1'),
])
def test_core_double_bond_stereo_is_kept(core, expected):
    mol = mace.AddSubsToMol(mace.MolFromSmiles(core),
                            {'R1': mace.MolFromSmiles('[*]c1ccccc1')})
    assert Chem.CanonSmiles(Chem.MolToSmiles(mol)) == Chem.CanonSmiles(expected)


def test_two_substituents_on_one_double_bond_keep_stereo():
    mol = mace.AddSubsToMol(mace.MolFromSmiles('[1*]/C=C/[2*]'),
                            {'R1': mace.MolFromSmiles('[*]C'),
                             'R2': mace.MolFromSmiles('[*]c1ccccc1')})
    assert Chem.CanonSmiles(Chem.MolToSmiles(mol)) == Chem.CanonSmiles('C/C=C/c1ccccc1')


# --- command-line preparation of complexes ------------------------

def _bipy_core_smiles():
    X = mace.ComplexFromLigands(BIPY_LIGANDS, '[Rh+]', 'SP')
    return mace.MolToSmiles(X.mol)


def test_cli_keeps_res_structs_during_stereomer_search():
    core = mace.MolFromSmiles(_bipy_core_smiles())
    mol = mace.AddSubsToMol(core, {'R1': mace.MolFromSmiles('[*]C'),
                                   'R2': mace.MolFromSmiles('[*][H]')})
    params = {'name': 't', 'geom': 'SP', 'complex': mace.MolToSmiles(mol),
              'res_structs': 3, 'regime': 'all', 'subs': {}}
    jobs = prepare_complexes(params)
    assert [X.maxResonanceStructures for X in jobs.values()] == [3]


def test_cli_keeps_res_structs_with_substituents():
    params = {'name': 't', 'geom': 'SP', 'complex': _bipy_core_smiles(),
              'res_structs': 3, 'regime': 'CA',
              'subs': {'R1': [('Me', '[*]C')], 'R2': [('H', '[*][H]')]}}
    jobs = prepare_complexes(params)
    assert [X.maxResonanceStructures for X in jobs.values()] == [3]


def test_cli_substituents_with_ligands_regime():
    params = {'name': 't', 'geom': 'SP', 'complex': _bipy_core_smiles(),
              'res_structs': 1, 'regime': 'ligands',
              'subs': {'R1': [('Me', '[*]C')], 'R2': [('H', '[*][H]')]}}
    jobs = prepare_complexes(params)
    assert list(jobs) == ['t_Me_H']
    X = jobs['t_Me_H']
    assert X.err_init is None
    assert len(X.GetStereomers('ligands', True, None, False)) == 1


# --- exit status of the command-line tools -------------------------------

def test_cli_input_error_gives_nonzero_exit_status(monkeypatch, tmp_path, capsys):
    monkeypatch.setattr(sys, 'argv', ['epic-mace', str(tmp_path)])  # no --name
    with pytest.raises(SystemExit) as excinfo:
        cli.main()
    assert excinfo.value.code == 1
    assert 'Input error' in capsys.readouterr().err


# --- representative conformers do not depend on the conformer order ------

def test_drop_close_energy_uses_energy_order():
    X = Complex(CISPLATIN, 'SP')
    for seed in (1, 2, 3):
        assert X.AddConformer(clearConfs = False, randomSeed = seed) >= 0
    # energies in conformer-ID order: 5.00, 0.00, 5.05
    for conf_id, energy in zip((0, 1, 2), (5.00, 0.00, 5.05)):
        for mol in (X.mol, X.mol3D, X.mol3Dx):
            mol.GetConformer(conf_id).SetDoubleProp('E', energy)
    # 5.00 and 5.05 differ by less than 0.1: one of them must be dropped
    assert X.GetRepresentativeConfs(numConfs = 5, dE = 25.0,
                                    dropCloseEnergy = True) == [1, 0]


# --- meridional rule and tripodal ligands ---------------------------------

def test_mer_rule_skips_arms_that_share_an_atom():
    # N4Py: a pyridine of the bis(2-pyridyl)methyl unit forms chelate rings
    # with the other pyridine and with the amine through the same CH atom;
    # the three donors are facial in every known complex
    n4py = 'c1cc[n:1]c(C[N:1](Cc2cccc[n:1]2)C(c2cccc[n:1]2)c2cccc[n:1]2)c1'
    X = mace.ComplexFromLigands([n4py, '[H-:1]'], '[Mn+]', 'OH')
    assert len(X.GetStereomers(regime = 'CA', merRule = True)) == 1


def test_mer_rule_still_applies_to_terpyridine():
    terpy = 'c1cc[n:1]c(c1)-c1cccc([n:1]1)-c1cccc[n:1]1'
    X = mace.ComplexFromLigands([terpy, '[Cl-:1]', '[Cl-:1]', '[Cl-:1]'], '[Ru+3]', 'OH')
    assert len(X.GetStereomers(regime = 'CA', merRule = True)) == 1
    assert len(X.GetStereomers(regime = 'CA', merRule = False)) == 2


def test_mer_rule_treats_three_bond_arm_as_flexible():
    # CSD ligand of UFUZEB: two bipyridines joined to a central pyridine by
    # CH2CH2 bridges; the seven-membered chelate rings allow facial donors
    ligand = 'c1cc[n:1]c(-c2cccc(CCc3cccc(CCc4cccc(-c5cccc[n:1]5)[n:1]4)[n:1]3)[n:1]2)c1'
    X = mace.ComplexFromLigands([ligand, '[C-:1]#[O+]'], '[Ru+2]', 'OH')
    assert X._FindMerOnly() == []
    assert len(X.GetStereomers(regime = 'CA', merRule = True)) == 4


def test_mer_rule_drops_contradictory_restrictions():
    # CSD ligand of POGNAB: the pyridine nitrogen would have to be trans to
    # both piperazine nitrogens; only the pyridine-diimine restriction stays
    ligand = 'CC1=[N:1]CCC[N:1]2CC[N:1](CCC[N:1]=C(C)c3cccc1[n:1]3)CC2'
    X = mace.ComplexFromLigands([ligand, '[C-:1]#[O+]'], '[Ru+2]', 'OH')
    assert len(X._FindMerOnly()) == 1
    assert len(X.GetStereomers(regime = 'CA', merRule = True)) == 1
