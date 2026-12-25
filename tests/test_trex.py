'''Tests of the exchange with the T-REX notation (mace/_trex.py). The
package "trex" is optional: without it only the "unavailable" status is
tested. The adapter was written for the revision mace._trex.TestedRevision
of https://github.com/KevlishviliGroup/trex'''

import csv, json, random, sys, warnings

import pytest
from rdkit import Chem

import mace
import mace.__main__ as cli
from mace import _trex
from mace._smiles_parsing import _WriteSmilesInOrder, _SetLabel

needs_trex = pytest.mark.skipif(not _trex._Available(),
                                reason = 'the trex package is not installed')

en = '[NH2:1]CC[NH2:1]'
SNS = 'C[S:1]CC[NH:1]CC[S:1]C'
PPh3 = '[P:1](c1ccccc1)(c1ccccc1)c1ccccc1'
SIX = ['[F-:1]', '[Cl-:1]', '[Br-:1]', '[I-:1]', '[NH3:1]', '[OH2:1]']


def stereomers(ligands, CA, geom, regime = 'CA', dropEnantiomers = False):
    X = mace.ComplexFromLigands(ligands, CA, geom)
    with warnings.catch_warnings():
        warnings.simplefilter('ignore')
        return X.GetStereomers(regime = regime, dropEnantiomers = dropEnantiomers)


def export(*args, **kwargs):
    Xs = stereomers(*args, **kwargs)
    return Xs, [X.GetTREX() for X in Xs]


def rewrite(X, seed):
    '''The same stereomer with another order of atoms and another
    orientation of the polyhedron'''
    rng = random.Random(seed)
    mol = Chem.Mol(X.mol)
    perm = list(range(mol.GetNumAtoms()))
    rng.shuffle(perm)
    mol = Chem.RenumberAtoms(mol, perm)
    k = rng.randrange(len(X._EqOrs[X.geom][1]))
    for atom in mol.GetAtoms():
        if atom.GetAtomMapNum():
            _SetLabel(atom, X._EqOrs[X.geom][atom.GetAtomMapNum()][k])
    Y = mace.Complex(_WriteSmilesInOrder(mol), X.geom)
    assert Y.IsEqual(X)

    return Y


def check_set(Xs, Ds):
    '''No two different stereomers share a verified string; a verified
    string is canonical'''
    from trex.parse_full import canonicalize_trex_full_string
    for i, D in enumerate(Ds):
        if D['trex_status'] == 'verified':
            assert canonicalize_trex_full_string(D['trex_string']) == D['trex_string']
        for j in range(i):
            if D['trex_string'] and D['trex_string'] == Ds[j]['trex_string']:
                assert D['trex_status'] == Ds[j]['trex_status'] == 'partial'
                assert D['trex_reason'] and Ds[j]['trex_reason']


#%% Without the package

def test_status_without_the_package(monkeypatch):
    monkeypatch.setattr(_trex, '_ImportError', 'ModuleNotFoundError: trex')
    X = stereomers(['[NH3:1]', '[NH3:1]', '[Cl-:1]', '[Cl-:1]'], '[Pt+2]', 'SP')[0]
    D = X.GetTREX()
    assert D['trex_status'] == 'unavailable' and D['trex_string'] is None
    assert 'not installed' in D['trex_reason']
    assert D['reference'].endswith('10.1039/D6DD00129G')
    assert D['tested_revision'] == _trex.TestedRevision
    # the files have no T-REX block then
    X.AddConformers(numConfs = 3)
    assert 'trex' not in json.loads(X.ToXYZBlock(0).splitlines()[1])


#%% Strings

@needs_trex
def test_platin():
    Xs, Ds = export(['[NH3:1]', '[NH3:1]', '[Cl-:1]', '[Cl-:1]'], '[Pt+2]', 'SP')
    found = {X.GetIUPACDescriptor()['descriptor']: D for X, D in zip(Xs, Ds)}
    L = 'Pt{+2} | L=[ SMILES:[Cl-], SMILES:[Cl-], SMILES:N, SMILES:N ] | '
    assert found['SP-4-2']['trex_string'] == L + 'MAP:{ (1:1, 3:1), (2:1, 4:1) }' # cis
    assert found['SP-4-1']['trex_string'] == L + 'MAP:{ (1:1, 2:1), (3:1, 4:1) }' # trans
    for D in Ds:
        assert D['trex_status'] == 'verified' and D['trex_reason'] is None
        assert D['oxidation_state'] == 2 and D['chirality_flag'] is None
        assert D['lost_centres'] == []


@needs_trex
def test_fac_and_mer():
    Xs, Ds = export(['[NH3:1]']*3 + ['[Cl-:1]']*3, '[Co+3]', 'OH')
    assert [D['trex_status'] for D in Ds] == ['verified', 'verified']
    assert Ds[0]['trex_string'] != Ds[1]['trex_string']
    assert all(D['trex_string'].endswith('| G:O') for D in Ds)


@needs_trex
def test_six_different_ligands():
    '''15 diastereomers, each of them is a pair of enantiomers'''
    Xs, Ds = export(SIX, '[Co+3]', 'OH')
    assert len(Xs) == 30
    assert all(D['trex_status'] == 'verified' for D in Ds)
    assert len(set(D['trex_string'] for D in Ds)) == 30
    assert len(set(D['trex_string'].split(' | X:')[0] for D in Ds)) == 15
    for i, X in enumerate(Xs):
        for j in range(i):
            if X.IsEnantiomer(Xs[j]):
                a, b = Ds[i]['trex_string'], Ds[j]['trex_string']
                assert a.split(' | X:')[0] == b.split(' | X:')[0]
                assert {Ds[i]['chirality_flag'], Ds[j]['chirality_flag']} == {'@', '@@'}
    check_set(Xs, Ds)


@needs_trex
def test_cis_and_trans_bis_chelate():
    Xs, Ds = export([en, en, '[Cl-:1]', '[Cl-:1]'], '[Co+3]', 'OH')
    assert all(D['trex_status'] == 'verified' for D in Ds)
    # the two cis enantiomers get opposite flags. The letter is not compared
    # with the skew-line symbol of the IUPAC descriptor: in the tested
    # revision of trex it depends on which of the two equivalent nitrogen
    # atoms of a chelate has the lower number in the MAP block, so it marks
    # the enantiomer only together with the canonical string
    flags = {X.GetIUPACDescriptor()['skew_line']: D['chirality_flag'] for X, D in zip(Xs, Ds)}
    assert flags[None] is None
    assert {flags['Delta'], flags['Lambda']} == {'Δ', 'Λ'}
    assert len(set(D['trex_string'] for D in Ds)) == 3


@needs_trex
@pytest.mark.parametrize('geom,n,n_maps', [('TET', 2, 1), ('TBP', 20, 10), ('SPY', 30, 15)])
def test_other_polyhedra(geom, n, n_maps):
    N = 4 if geom == 'TET' else 5
    Xs, Ds = export(SIX[:N], '[Fe+3]', geom)
    assert len(Xs) == n
    assert all(D['trex_status'] == 'verified' for D in Ds)
    assert len(set(D['trex_string'] for D in Ds)) == n
    assert len(set(D['trex_string'].split(' | X:')[0] for D in Ds)) == n_maps
    check_set(Xs, Ds)


@needs_trex
def test_string_does_not_depend_on_the_input():
    cases = [(SIX, '[Co+3]', 'OH', 'CA'),
             ([en, en, '[Cl-:1]', '[Cl-:1]'], '[Co+3]', 'OH', 'CA'),
             (['[NH2:1]C[C@H](C)[NH2:1]', '[NH2:1]CC(=O)[O-:1]', '[Cl-:1]', '[NH3:1]'], '[Co+3]', 'OH', 'CA'),
             (['C[P:1](CC)c1ccccc1', '[NH3:1]', '[Cl-:1]', '[Cl-:1]'], '[Pt+2]', 'SP', 'all'),
             (SIX[:5], '[Fe+3]', 'TBP', 'CA'), (SIX[:5], '[Fe+3]', 'SPY', 'CA')]
    for ligands, CA, geom, regime in cases:
        Xs, Ds = export(ligands, CA, geom, regime)
        for seed, (X, D) in enumerate(list(zip(Xs, Ds))[:6]):
            D2 = rewrite(X, seed).GetTREX()
            assert (D2['trex_string'], D2['trex_status']) == (D['trex_string'], D['trex_status'])
    # the order of the ligands
    a = export(SIX, '[Co+3]', 'OH')[1]
    b = export(SIX[::-1], '[Co+3]', 'OH')[1]
    assert sorted(D['trex_string'] for D in a) == sorted(D['trex_string'] for D in b)


@needs_trex
def test_stereocentres_of_the_ligands_are_kept():
    # carbon atom of propane-1,2-diamine
    Xs, Ds = export(['[NH2:1]C[C@H](C)[NH2:1]']*2 + ['[Cl-:1]']*2, '[Co+3]', 'OH')
    assert len(Xs) == 8
    assert all(D['trex_status'] == 'verified' and 'C[C@H](N)CN' in D['trex_string'] for D in Ds)
    assert len(set(D['trex_string'] for D in Ds)) == 8
    S = export(['[NH2:1]C[C@@H](C)[NH2:1]']*2 + ['[Cl-:1]']*2, '[Co+3]', 'OH')[1]
    assert not set(D['trex_string'] for D in Ds) & set(D['trex_string'] for D in S)
    # phosphorus donor atom: its configuration exists in the free ligand
    Xs, Ds = export(['C[P:1](CC)c1ccccc1', '[NH3:1]', '[Cl-:1]', '[Cl-:1]'], '[Pt+2]', 'SP', 'all')
    assert len(Xs) == 4
    assert all(D['trex_status'] == 'verified' for D in Ds)
    assert len(set(D['trex_string'] for D in Ds)) == 4
    assert sorted('[P@@]' in D['trex_string'] for D in Ds) == [False, False, True, True]


@needs_trex
def test_isotopes_and_hydrides():
    Xs, Ds = export(['[15NH3:1]', '[NH3:1]', '[Cl-:1]', '[Cl-:1]'], '[Pt+2]', 'SP')
    assert len(Xs) == 2
    assert all(D['trex_status'] == 'verified' and '[15NH3]' in D['trex_string'] for D in Ds)
    assert len(set(D['trex_string'] for D in Ds)) == 2
    Xs, Ds = export(['[H-:1]', '[2H-:1]', '[C-:1]#[O+]', '[C-:1]#[O+]'], '[Pt+2]', 'SP')
    assert all(D['trex_status'] == 'verified' for D in Ds)
    assert all('SMILES:[H-]' in D['trex_string'] and 'SMILES:[2H-]' in D['trex_string'] for D in Ds)
    assert all(D['oxidation_state'] == 2 for D in Ds)


#%% What the strings do not keep

@needs_trex
def test_tris_chelate_has_no_chirality_flag():
    '''trex.chirality.compute_chirality returns nothing for a
    tris(bidentate) complex at the ideal positions of the octahedron, so
    the two enantiomers have one string and the status is "partial"'''
    Xs, Ds = export([en, en, en], '[Co+3]', 'OH')
    assert len(Xs) == 2 and Xs[0].IsEnantiomer(Xs[1])
    assert Ds[0]['trex_string'] == Ds[1]['trex_string']
    for D in Ds:
        assert D['trex_status'] == 'partial' and D['chirality_flag'] is None
        assert 'both enantiomers' in D['trex_reason']
    # the IUPAC descriptors do distinguish them
    assert len(set(X.GetIUPACDescriptor()['text'] for X in Xs)) == 2
    check_set(Xs, Ds)


@needs_trex
def test_nine_states_of_the_SNS_complex():
    '''The configuration of the coordinated N-H group does not exist in
    the free ligand: the nine states give five strings'''
    Xs, Ds = export([SNS, '[H-:1]', '[H-:1]', PPh3], '[Ru+2]', 'OH', 'all')
    assert len(Xs) == 9
    assert len(set(D['trex_string'] for D in Ds)) == 5
    for X, D in zip(Xs, Ds):
        assert D['trex_status'] == 'partial'
        assert len(D['lost_centres']) == 1
        n = D['lost_centres'][0]
        assert f'configuration of N{n} exists only in the complex' in D['trex_reason']
    # without the N-H configuration the strings are complete
    Xs, Ds = export([SNS, '[H-:1]', '[H-:1]', PPh3], '[Ru+2]', 'OH', 'CA')
    assert len(Xs) == 5
    assert all(D['trex_status'] == 'verified' for D in Ds)
    assert len(set(D['trex_string'] for D in Ds)) == 5
    check_set(Xs, Ds)


@needs_trex
def test_string_of_another_stereomer_is_not_given_out():
    '''For a ligand with a symmetric backbone the canonicalization of the
    tested revision of trex can rename equivalent donor atoms one by one
    and so turn the MAP of one stereomer into that of another one. The
    round trip finds it, such a string is not returned.'''
    ligands = ['c1cc[n:1]c(C[NH:1]CC[NH:1]Cc2cccc[n:1]2)c1', '[NH3:1]', '[Cl-:1]']
    X = mace.ComplexFromLigands(ligands, '[Ru+2]', 'OH')
    with warnings.catch_warnings():
        warnings.simplefilter('ignore')
        Xs = X.GetStereomers(regime = 'CA', dropEnantiomers = False, rules = 'label')
    Ds = [X.GetTREX() for X in Xs]
    statuses = [D['trex_status'] for D in Ds]
    assert 'verified' in statuses
    for D in Ds:
        if D['trex_status'] == 'unsupported':
            assert D['trex_string'] is None and D['chirality_flag'] is None
            assert 'another stereomer' in D['trex_reason']
    check_set(Xs, Ds)
    strings = [D['trex_string'] for D in Ds if D['trex_status'] == 'verified']
    assert len(strings) == len(set(strings))


@needs_trex
def test_unsupported_complexes():
    X = mace.ComplexFromLigands(['[Cl-:1]', '[Cl-:1]', '[NH3:1]', '[*:1]([CH2])[CH2]'], '[Pt+2]', 'SP')
    D = X.GetStereomers('CA')[0].GetTREX()
    assert D['trex_status'] == 'unsupported' and D['trex_string'] is None
    assert 'haptic' in D['trex_reason']
    # positions are not defined
    X = mace.ComplexFromLigands(['[NH3:1]', '[NH3:1]', '[Cl-:1]', '[Cl-:1]'], '[Pt+2]', 'SP')
    D = X.GetTREX()
    assert D['trex_status'] == 'unsupported' and 'not defined' in D['trex_reason']
    # vacant positions
    X = mace.Complex('[NH3:1]->[Pt+2](<-[NH3:2])<-[Cl-:3]', 'SP')
    D = X.GetTREX()
    assert D['trex_status'] == 'unsupported' and 'positions' in D['trex_reason']


#%% Output

@needs_trex
def test_xyz_file_keeps_the_string(tmp_path):
    X = stereomers(SIX, '[Co+3]', 'OH')[0]
    X.AddConformers(numConfs = 3)
    assert X.GetNumConformers()
    D = X.GetTREX()
    path = str(tmp_path / 'Co.xyz')
    X.ToXYZ(path, 0)
    info = json.loads(open(path).read().splitlines()[1])
    assert info['trex']['string'] == D['trex_string']
    assert info['trex']['status'] == 'verified'
    assert info['trex']['tested_revision'] == _trex.TestedRevision
    Y = mace.ComplexFromXYZFile(path)
    assert Y.GetTREX()['trex_string'] == D['trex_string']
    Y.ToXYZ(str(tmp_path / 'Co2.xyz'), 0)
    assert open(path).read() == open(tmp_path / 'Co2.xyz').read()


@needs_trex
def test_search_records():
    X = mace.ComplexFromLigands([en, en, '[Cl-:1]', '[Cl-:1]'], '[Co+3]', 'OH')
    search = X.FindStereomers(regime = 'CA', dropEnantiomers = False, numConfs = 1)
    records = [r for r in search.records if not r['rule_flags']]
    assert all(r['trex_status'] == 'verified' and r['trex_reason'] is None for r in records)
    assert sorted(r['trex'].split('X:')[-1] if 'X:' in r['trex'] else '' for r in records) == ['', 'Δ', 'Λ']


def test_cli_tables(monkeypatch, capsys, tmp_path):
    argv = [tmp_path, '--name', 'Co', '--geom', 'OH', '--CA', '[Co+3]',
            '--ligands', en, en, '[Cl-:1]', '[Cl-:1]',
            '--regime', 'CA', '--num-confs', '1', '--get-enantiomers']
    monkeypatch.setattr(sys, 'argv', ['epic-mace'] + [str(_) for _ in argv])
    cli.main()
    capsys.readouterr()
    isomers = list(csv.DictReader(open(tmp_path / 'Co_isomers.csv', encoding = 'utf-8')))
    conformers = list(csv.DictReader(open(tmp_path / 'Co_conformers.csv', encoding = 'utf-8')))
    assert {'trex', 'trex_status', 'trex_reason'} <= set(isomers[0])
    assert 'trex' in conformers[0]
    if not _trex._Available():
        assert all(row['trex_status'] == 'unavailable' and not row['trex'] for row in isomers)
        return
    assert all(row['trex_status'] == 'verified' for row in isomers)
    assert len(set(row['trex'] for row in isomers)) == 3
    assert all(row['trex'].startswith('Co{+3} | L=[ SMILES:NCCN, SMILES:NCCN') for row in isomers)
    assert set(row['trex'] for row in conformers) == set(row['trex'] for row in isomers)
