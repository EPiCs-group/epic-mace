'''Reproducible atom numbering, family code, order of stereomers and choice
of the enantiomer (docs/source/numbering.rst).'''

import csv, glob, json, os, random, sys, warnings

import numpy as np
import pytest
from rdkit import Chem

import mace
import mace.__main__ as cli
from mace._smiles_parsing import _WriteSmilesInOrder


SUBS = {'H': '[*][H]', 'Me': '[*]C', 'OMe': '[*]OC',
        'CF3': '[*]C(F)(F)F', 'tBu': '[*]C(C)(C)C'}
EXAMPLES = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), 'examples')


def bpy(R1, R2, n):
    return f'{R1}c1cc[n:{n}]c(c1)-c1cc({R2})cc[n:{n+1}]1'


def core_mol(ligands, CA, geom):
    X = mace.ComplexFromLigands(ligands, CA, geom)
    return mace.MolFromSmiles(mace.MolToSmiles(X.mol))


def member(core, geom, **Rs):
    '''Member of the family of the core'''
    mol, template = mace.Template.FromCore(core, {R: mace.MolFromSmiles(SUBS[name]) for R, name in Rs.items()})
    X = mace.ComplexFromMol(mol, geom)
    X.SetTemplate(template)
    return X


def output_graph(X, n = None):
    '''Symbols and bonds of the first n atoms in the output order'''
    order = X.GetNumbering()['order']
    n = len(order) if n is None else n
    number = {idx: k for k, idx in enumerate(order)}
    symbols = [X.mol3D.GetAtomWithIdx(idx).GetSymbol() for idx in order[:n]]
    bonds = set()
    for b in X.mol3D.GetBonds():
        i, j = number[b.GetBeginAtomIdx()], number[b.GetEndAtomIdx()]
        if i < n and j < n:
            bonds.add( (min(i, j), max(i, j), str(b.GetBondType())) )
    return symbols, bonds


def shuffled(X, seed):
    '''The same complex written with another order of atoms'''
    perm = list(range(X.mol.GetNumAtoms()))
    random.Random(seed).shuffle(perm)
    return mace.Complex(_WriteSmilesInOrder(Chem.RenumberAtoms(X.mol, perm)), X.geom)


@pytest.fixture(scope = 'module')
def ru_bpy_core():
    return core_mol([bpy('[1*]', '[1*]', 1), bpy('[1*]', '[1*]', 3), '[Cl-:5]', '[Cl-:6]'], '[Ru+2]', 'OH')


# numbering of a family

def test_core_atoms_have_fixed_numbers_in_a_family(ru_bpy_core):
    # Ru(4,4'-R2-bpy)2Cl2, four occurrences of R1: Ru, 6 donor atoms, 20 C
    # and 12 H of the core are atoms 0-38 for all substituents and stereomers
    reference = None
    codes = None
    for name in SUBS:
        Xs = member(ru_bpy_core, 'OH', R1 = name).GetStereomers('CA')
        assert len(Xs) == 2
        for X in Xs:
            info = X.GetNumbering()
            assert info['scheme'] == 'template-1'
            assert info['n_core'] == 39 and info['n_donors'] == 6
            assert len(info['sites']) == 4
            graph = output_graph(X, 39)
            assert graph[0][:7] == ['Ru', 'Cl', 'Cl', 'N', 'N', 'N', 'N']
            if reference is None:
                reference = graph
            assert graph == reference
            # substituents follow the core, site by site
            assert len(set(len(site['atoms']) for site in info['sites'])) == 1
            atoms = [n for site in info['sites'] for n in site['atoms']]
            assert atoms == list(range(39, X.mol3D.GetNumAtoms()))
        # the same stereomers have the same codes in all members
        found = [X.GetFamilyCode() for X in Xs]
        if codes is None:
            codes = found
        assert found == codes


def test_hydrogen_substituent_is_an_atom_of_the_site(ru_bpy_core):
    X = member(ru_bpy_core, 'OH', R1 = 'H').GetStereomers('CA')[0]
    info = X.GetNumbering()
    assert [site['atoms'] for site in info['sites']] == [[39], [40], [41], [42]]
    assert info['ambiguous'] == []
    assert all(X.mol3D.GetAtomWithIdx(info['order'][n]).GetSymbol() == 'H' for n in range(39, 43))


def test_stereomers_of_a_complex_share_the_order_of_atoms():
    X = mace.ComplexFromLigands(['CC[S:1]CC[NH:2]CC[S:3]CC', '[P:4](c1ccccc1)(c1ccccc1)c1ccccc1',
                                 '[H-:5]', '[H-:6]'], '[Ru+2]', 'OH')
    Xs = X.GetStereomers('all', False)
    graphs = [output_graph(Y) for Y in Xs]
    assert all(graph == graphs[0] for graph in graphs)
    # the central atom, then the donor atoms including hydrides
    assert graphs[0][0][0] == 'Ru'
    assert sorted(graphs[0][0][1:7]) == ['H', 'H', 'N', 'P', 'S', 'S']


def test_numbering_does_not_depend_on_the_input():
    A = [bpy('C', 'OC', 1), bpy('C', 'OC', 3), '[Cl-:5]', '[Cl-:6]']
    # the same ligands written in another way and listed in another order
    B = ['[Cl-:1]', 'COc1cc[n:1]c(-c2cc(C)cc[n:1]2)c1', '[Cl-:1]', '[n:1]1ccc(C)cc1-c1cc(OC)cc[n:1]1']
    results = []
    for ligands in (A, B):
        Xs = mace.ComplexFromLigands(ligands, '[Ru+2]', 'OH').GetStereomers('CA')
        results.append( ([X.GetFamilyCode() for X in Xs], [output_graph(X) for X in Xs]) )
    assert results[0][0] == results[1][0]
    assert len(results[0][0]) == 5
    assert results[0][1] == results[1][1]


def test_code_does_not_depend_on_the_order_of_atoms():
    X = mace.ComplexFromLigands(['C[C@H]([NH2:2])C[NH2:1]', 'Cc1cc[n:3]c(c1)-c1cccc[n:4]1',
                                 '[Cl-:5]', '[Cl-:6]'], '[Co+3]', 'OH')
    for Y in X.GetStereomers('all', False):
        for seed in range(3):
            Z = shuffled(Y, seed)
            assert Z.IsEqual(Y)
            assert Z.GetFamilyCode() == Y.GetFamilyCode()
            assert Z.GetStereoInfo()['mirror_code'] == Y.GetStereoInfo()['mirror_code']


# family code

COMPLEXES = [
    (['[NH3:1]', '[NH3:1]', '[Cl-:1]', '[Cl-:1]'], '[Pt+2]', 'SP', 'CA'),
    (['[NH3:1]', '[NH3:1]', '[NH3:1]', '[Cl-:1]', '[Cl-:1]', '[Cl-:1]'], '[Co+3]', 'OH', 'CA'),
    (['[NH2:1]CC[NH2:1]', '[NH2:1]CC[NH2:1]', '[NH2:1]CC[NH2:1]'], '[Co+3]', 'OH', 'CA'),
    (['[NH2:1]CC[NH2:1]', '[NH2:1]CC[NH2:1]', '[Cl-:1]', '[Cl-:1]'], '[Co+3]', 'OH', 'CA'),
    (['CC[S:1]CC[NH:2]CC[S:3]CC', '[P:4](c1ccccc1)(c1ccccc1)c1ccccc1', '[H-:5]', '[H-:6]'], '[Ru+2]', 'OH', 'all'),
    (['C[NH:1]CC[NH:1]CC[NH:1]C', '[C-:1]#[O+]', '[Cl-:1]', '[Br-:1]'], '[Ru+2]', 'OH', 'all'),
    (['CN1C=CN(C)[C:1]1', 'CN1C=CN(C)[C:1]1', '[Cl-:1]', '[N:1]#CC'], '[Pd+2]', 'SP', 'CA'),
    (['[O-:1]C(=O)c1cccc[n:1]1', '[O-:1]C(=O)c1cccc[n:1]1', '[Cl-:1]', '[Cl-:1]'], '[Ru+3]', 'OH', 'CA'),
    (['[F-:1]', '[Cl-:1]', '[Br-:1]', '[I-:1]', '[NH3:1]'], '[Fe+3]', 'TBP', 'CA'),
    (['[F-:1]', '[Cl-:1]', '[Br-:1]', '[I-:1]'], '[Ti+4]', 'TET', 'CA'),
]

@pytest.mark.parametrize('ligands,CA,geom,regime', COMPLEXES)
def test_code_agrees_with_the_comparison_of_complexes(ligands, CA, geom, regime):
    X = mace.ComplexFromLigands(ligands, CA, geom)
    with warnings.catch_warnings():
        warnings.simplefilter('ignore')
        Xs = X.GetStereomers(regime, False, None, False, rules = 'label')
    infos = [Y.GetStereoInfo() for Y in Xs]
    codes = [info['family_code'] for info in infos]
    assert len(set(codes)) == len(codes)
    keys = [Y._GetAssignment()['code'] for Y in Xs]
    assert keys == sorted(keys)
    for i, Y in enumerate(Xs):
        assert infos[i]['canonical']
        assert infos[i]['chiral'] == Y.IsEnantiomeric()
        for j, Z in enumerate(Xs):
            assert Y.IsEnantiomer(Z) == (infos[i]['mirror_code'] == codes[j])


def test_cis_and_trans_have_different_codes_for_any_order_of_ligands():
    found = set()
    for ligands in (['[NH3:1]', '[NH3:1]', '[Cl-:1]', '[Cl-:1]'],
                    ['[Cl-:1]', '[NH3:1]', '[Cl-:1]', '[NH3:1]']):
        Xs = mace.ComplexFromLigands(ligands, '[Pt+2]', 'SP').GetStereomers('CA')
        found.add(tuple(X.GetFamilyCode() for X in Xs))
    assert len(found) == 1
    codes = found.pop()
    assert len(codes) == 2 and codes[0] != codes[1]
    # fixed input: cis and trans by donor labels
    cis = mace.ComplexFromLigands(['[NH3:1]', '[NH3:2]', '[Cl-:3]', '[Cl-:4]'], '[Pt+2]', 'SP')
    trans = mace.ComplexFromLigands(['[NH3:1]', '[NH3:3]', '[Cl-:2]', '[Cl-:4]'], '[Pt+2]', 'SP')
    assert {cis.GetFamilyCode(), trans.GetFamilyCode()} == set(codes)
    assert cis.GetStereoInfo()['chiral'] is False and cis.GetStereoInfo()['mirror_dropped'] is None


def test_code_is_not_defined_without_positions_of_donor_atoms():
    X = mace.ComplexFromLigands(['[NH3:1]', '[NH3:1]', '[Cl-:1]', '[Cl-:1]'], '[Pt+2]', 'SP')
    assert X.GetFamilyCode() is None
    assert X.GetStereoInfo()['chiral'] is None
    assert X.GetNumbering()['order'][0] == X._idx_CA


# order of stereomers and choice of the enantiomer

@pytest.mark.parametrize('R1,R2,n_all,n_kept', [('Me', 'Me', 3, 2), ('Me', 'OMe', 8, 5)])
def test_two_variable_arms_of_bipyridine(R1, R2, n_all, n_kept):
    core = core_mol([bpy('[1*]', '[2*]', 1), bpy('[1*]', '[2*]', 3), '[Cl-:5]', '[Cl-:6]'], '[Ru+2]', 'OH')
    X = member(core, 'OH', R1 = R1, R2 = R2)
    assert len(X.GetStereomers('CA', False)) == n_all
    assert len(X.GetStereomers('CA', True)) == n_kept


def test_ru_sns_pincer_counts():
    X = mace.ComplexFromLigands(['CC[S:1]CC[NH:2]CC[S:3]CC', '[P:4](c1ccccc1)(c1ccccc1)c1ccccc1',
                                 '[H-:5]', '[H-:5]'], '[Ru+2]', 'OH')
    assert (len(X.GetStereomers('CA', False)), len(X.GetStereomers('CA', True))) == (5, 4)
    assert (len(X.GetStereomers('all', False)), len(X.GetStereomers('all', True))) == (36, 23)


def test_stereomers_are_sorted_and_the_smaller_code_is_kept():
    A = [bpy('C', 'OC', 1), bpy('C', 'OC', 3), '[Cl-:5]', '[Cl-:6]']
    B = [A[2], A[1], A[3], A[0]]
    kept = []
    for ligands in (A, B):
        X = mace.ComplexFromLigands(ligands, '[Ru+2]', 'OH')
        both = X.GetStereomers('CA', False)
        keys = [Y._GetAssignment()['code'] for Y in both]
        assert keys == sorted(keys)
        assert all(Y.GetStereoInfo()['mirror_dropped'] is False for Y in both)
        Xs = X.GetStereomers('CA', True)
        for Y in Xs:
            A_ = Y._GetAssignment()
            info = Y.GetStereoInfo()
            assert info['mirror_dropped'] == info['chiral']
            assert A_['code'] <= A_['mirror']
            # the dropped mirror image is among the stereomers found without dropping
            if info['chiral']:
                assert info['mirror_code'] in [Z.GetFamilyCode() for Z in both]
        kept.append([Y.GetFamilyCode() for Y in Xs])
    assert kept[0] == kept[1]


def test_both_diastereomers_are_kept_for_a_fixed_chiral_ligand():
    X = mace.ComplexFromLigands(['C[C@H]([NH2:1])[C@H](C)[NH2:1]', '[NH2:1]CC[NH2:1]', '[Cl-:1]', '[Cl-:1]'], '[Co+3]', 'OH')
    both = X.GetStereomers('CA', False)
    Xs = X.GetStereomers('CA', True)
    assert len(Xs) == len(both) == 3
    assert all(Y.GetStereoInfo()['mirror_dropped'] is False for Y in Xs)
    assert len([Y for Y in Xs if Y.GetStereoInfo()['chiral']]) == 3


def test_legacy_numbering_keeps_the_previous_behaviour():
    ligands = [bpy('C', 'OC', 1), bpy('C', 'OC', 3), '[Cl-:5]', '[Cl-:6]']
    X = mace.ComplexFromLigands(ligands, '[Ru+2]', 'OH')
    X.numbering = 'legacy'
    Xs = X.GetStereomers('CA')
    expected = X._GetStereomers('CA', True)
    assert len(Xs) == len(expected) == 5
    assert all(Y.IsEqual(Z) for Y, Z in zip(Xs, expected))
    Y = Xs[0]
    assert Y.numbering == 'legacy'
    assert Y.GetNumbering() == {'scheme': 'legacy', 'order': list(range(Y.mol3D.GetNumAtoms()))}
    Y.AddConformer(randomSeed = 1)
    info = json.loads(Y.ToXYZBlock(0).splitlines()[1])
    assert 'numbering' not in info and 'stereo' not in info
    symbols = [line.split()[0] for line in Y.ToXYZBlock(0).splitlines()[2:]]
    assert symbols == [a.GetSymbol() for a in Y.mol3D.GetAtoms()]
    X.numbering = 'other'
    with pytest.raises(ValueError, match = 'Unknown numbering'):
        X.GetStereomers('CA')


# output and import

def test_xyz_round_trip(ru_bpy_core, tmp_path):
    for name in ('H', 'OMe'):
        for k, X in enumerate(member(ru_bpy_core, 'OH', R1 = name).GetStereomers('CA')):
            X.AddConformers(numConfs = 2, randomSeed = 7)
            assert X.GetNumConformers() >= 1
            path = str(tmp_path / f'{name}{k}.xyz')
            X.ToMultipleXYZ(path)
            text = open(path).read()
            info = json.loads(text.splitlines()[1])
            assert info['stereo'] == X.GetStereoInfo()
            assert info['numbering']['n_core'] == 39
            assert info['numbering']['order'] == X.GetNumbering()['order']
            # coordinates of the file are those of the Python interface
            symbols, coords = X.GetOutputAtoms(0)
            lines = text.splitlines()[2:2 + len(symbols)]
            assert [line.split()[0] for line in lines] == symbols
            assert np.allclose([[float(v) for v in line.split()[1:]] for line in lines], coords, atol = 1e-4)
            # import and export give the same file: frames, coordinates, description
            Y = mace.ComplexFromXYZFile(path)
            assert Y.IsEqual(X)
            assert Y.GetNumConformers() == X.GetNumConformers()
            assert Y.ToMultipleXYZBlock() == text
            # the internal order of the imported complex is restored
            conf_X, conf_Y = X.mol3D.GetConformer(0), Y.mol3D.GetConformer(0)
            assert np.allclose(conf_X.GetPositions(), conf_Y.GetPositions(), atol = 1e-4)


def test_files_of_previous_versions_are_read():
    paths = sorted(glob.glob(os.path.join(EXAMPLES, '01_complex', '*', '*.xyz')))
    assert paths
    X = mace.ComplexFromXYZFile(paths[0])
    assert X.GetNumConformers() >= 1
    assert X.GetFamilyCode() is not None


def test_bad_order_in_a_file_is_rejected(tmp_path):
    X = mace.ComplexFromLigands(['[NH3:1]', '[NH3:2]', '[Cl-:3]', '[Cl-:4]'], '[Pt+2]', 'SP')
    X.AddConformer(randomSeed = 1)
    lines = X.ToXYZBlock(0).splitlines()
    info = json.loads(lines[1])
    info['numbering']['order'][0] = info['numbering']['order'][1]
    lines[1] = json.dumps(info)
    path = str(tmp_path / 'bad.xyz')
    with open(path, 'w') as outf:
        outf.write('\n'.join(lines) + '\n')
    with pytest.raises(ValueError, match = 'permutation'):
        mace.ComplexFromXYZFile(path)


def test_generated_cp_hydrogens_are_the_last_atoms():
    # ferrocene: one hydrogen of each Cp ring is added on export
    X = mace.ComplexFromLigands(['[*:1][C-]1C=CC=C1', '[*:1][C-]1C=CC=C1'], '[Fe+2]', 'SAN')
    Y = X.GetStereomers('CA')[0]
    Y.AddConformer(randomSeed = 3)
    block = Y.ToXYZBlock(0)
    meta = json.loads(block.splitlines()[1])['numbering']
    symbols = [line.split()[0] for line in block.splitlines()[2:]]
    assert symbols[0] == 'Fe' and symbols[1:3] == ['X', 'X']
    n = meta['n_generated']
    assert n == 2 and n == len(symbols) - Y.mol3D.GetNumAtoms()
    assert symbols[-2:] == ['H', 'H'] and symbols.count('H') == 10
    assert meta['order'][len(symbols) - n:] == list(range(Y.mol3D.GetNumAtoms(), len(symbols)))
    # (a file with generated hydrogens cannot be read back: this was so
    # before the template numbering as well)


# templates

def test_template_must_describe_the_complex(ru_bpy_core):
    mol, template = mace.Template.FromCore(ru_bpy_core, {'R1': mace.MolFromSmiles(SUBS['Me'])})
    X = member(ru_bpy_core, 'OH', R1 = 'OMe')
    with pytest.raises(ValueError, match = 'does not describe'):
        X.SetTemplate(template)
    assert template.n_heavy_core == 27
    assert template.kinds[:7] == ['CA'] + ['donor']*6
    assert [site['R'] for site in template.sites] == ['R1']*4


def test_substituted_complex_is_the_same_with_and_without_a_template(ru_bpy_core):
    Rs = {'R1': mace.MolFromSmiles(SUBS['CF3'])}
    mol, template = mace.Template.FromCore(ru_bpy_core, Rs)
    assert mace.MolToSmiles(mol) == mace.MolToSmiles(mace.AddSubsToMol(ru_bpy_core, Rs))


# command line

def test_cli_writes_tables_and_family_numbering(monkeypatch, capsys, tmp_path):
    argv = [tmp_path, '--name', 'Ru', '--geom', 'OH', '--CA', '[Ru+2]',
            '--ligands', bpy('[1*]', '[1*]', 1), bpy('[1*]', '[1*]', 1), '[Cl-:1]', '[Cl-:1]',
            '--regime', 'CA', '--num-confs', '1',
            '--substituents-file', os.path.join(EXAMPLES, 'default_subs.yaml'),
            '--R1', 'H', 'Me']
    monkeypatch.setattr(sys, 'argv', ['epic-mace'] + [str(_) for _ in argv])
    cli.main()
    capsys.readouterr()
    isomers = list(csv.DictReader(open(tmp_path / 'Ru_isomers.csv')))
    conformers = list(csv.DictReader(open(tmp_path / 'Ru_conformers.csv')))
    assert [row['name'] for row in isomers] == ['Ru_H', 'Ru_H', 'Ru_Me', 'Ru_Me']
    assert [row['family_code'] for row in isomers[:2]] == [row['family_code'] for row in isomers[2:]]
    assert [row['mirror_dropped'] for row in isomers[:2]] == ['True', 'False']
    assert len(conformers) == 4
    cores = []
    for row in conformers:
        path = tmp_path / row['file']
        lines = open(path).read().splitlines()
        info = json.loads(lines[1])
        assert info['stereo']['family_code'] == row['family_code']
        cores.append([line.split()[0] for line in lines[2:2 + info['numbering']['n_core']]])
    assert all(core == cores[0] for core in cores) and len(cores[0]) == 39


def test_haptic_complex_round_trip(tmp_path):
    # Zeise-type complex: the centroid of ethylene is a donor "atom"
    X = mace.ComplexFromLigands(['[Cl-:1]', '[Cl-:1]', '[NH3:1]', '[*:1]([CH2])[CH2]'], '[Pt+2]', 'SP')
    Xs = X.GetStereomers('CA')
    assert len(Xs) == 2
    for k, Y in enumerate(Xs):
        Y.AddConformer(randomSeed = 5)
        symbols, coords = Y.GetOutputAtoms(0)
        assert symbols[0] == 'Pt' and sorted(symbols[1:5]) == ['Cl', 'Cl', 'N', 'X']
        path = str(tmp_path / f'{k}.xyz')
        Y.ToXYZ(path, 0)
        Z = mace.ComplexFromXYZFile(path)
        assert Z.ToXYZBlock(0) == open(path).read()


def test_symmetric_member_lists_the_codes_of_the_less_symmetric_ones():
    # square-planar Rh(bpy)(Cl)(MeCN) with different R-sites on the two rings:
    # for R1 = R2 the two arrangements of the core are one stereomer
    core = core_mol([bpy('[1*]', '[2*]', 1), '[N:3]#CC', '[Cl-:4]'], '[Rh+]', 'SP')
    codes = {}
    for R1, R2 in (('H', 'H'), ('Me', 'Me'), ('H', 'Me'), ('Me', 'OMe')):
        Xs = member(core, 'SP', R1 = R1, R2 = R2).GetStereomers('CA')
        codes[(R1, R2)] = [X.GetStereoInfo() for X in Xs]
    assert [len(infos) for infos in codes.values()] == [1, 1, 2, 2]
    unsym = [info['family_code'] for info in codes[('H', 'Me')]]
    assert unsym == [info['family_code'] for info in codes[('Me', 'OMe')]]
    assert all(info['equivalent_codes'] == [info['family_code']] for info in codes[('H', 'Me')])
    for key in (('H', 'H'), ('Me', 'Me')):
        info = codes[key][0]
        assert info['family_code'] == min(unsym)
        assert info['equivalent_codes'] == sorted(unsym)
