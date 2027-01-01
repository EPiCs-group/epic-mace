'''IUPAC stereodescriptors (docs/source/iupac.rst). The expected values are
the examples of the IUPAC Recommendations 2005 (Red Book), Section IR-9.3;
the priority numbers are always computed by the package.'''

import csv, json, sys, warnings

import pytest
from rdkit import Chem

import mace
import mace.__main__ as cli
from mace._smiles_parsing import _WriteSmilesInOrder


en = '[NH2:1]CC[NH2:1]'
PMe2Ph = '[P:{}](C)(C)c1ccccc1'


def stereomers(ligands, CA, geom, regime = 'CA', dropEnantiomers = False):
    X = mace.ComplexFromLigands(ligands, CA, geom)
    with warnings.catch_warnings():
        warnings.simplefilter('ignore')
        return X.GetStereomers(regime = regime, dropEnantiomers = dropEnantiomers)


def descriptors(*args, **kwargs):
    return sorted(X.GetIUPACDescriptor()['descriptor'] for X in stereomers(*args, **kwargs))


def relabel(X, perm):
    '''The same complex with the donor positions permuted'''
    mol = Chem.Mol(X.mol)
    for atom in mol.GetAtoms():
        if atom.GetAtomMapNum():
            num = perm[atom.GetAtomMapNum()]
            atom.SetAtomMapNum(num)
            atom.SetIsotope(num)

    return mace.Complex(_WriteSmilesInOrder(mol), X.geom)


def priorities(D):
    return sorted((item['element'], item['priority']) for item in D['priorities'])


#%% Square-planar centres, IR-9.3.3.3

@pytest.mark.parametrize('ligands', [
    ['[NH3:1]', '[NH3:1]', '[Cl-:1]', '[Cl-:1]'],
    ['[Cl-:1]', '[NH3:1]', '[Cl-:1]', '[NH3:1]'],
    ['[Cl-:1]', '[Cl-:1]', '[NH3:1]', '[NH3:1]'],
])
def test_platin_cis_and_trans(ligands):
    Xs = stereomers(ligands, '[Pt+2]', 'SP')
    assert sorted(X.GetIUPACDescriptor()['descriptor'] for X in Xs) == ['SP-4-1', 'SP-4-2']
    for X in Xs:
        D = X.GetIUPACDescriptor()
        cl = [item['position'] for item in D['priorities'] if item['element'] == 'Cl']
        trans = abs(cl[0] - cl[1]) == 2 # positions 1-4 go around the square
        assert D['descriptor'] == ('SP-4-1' if trans else 'SP-4-2')
        assert D['status'] == 'assigned' and D['chirality_symbol'] is None
        assert priorities(D) == [('Cl', '1'), ('Cl', '1'), ('N', '2'), ('N', '2')]


def test_explicit_positions_of_platin():
    cis = mace.Complex('[NH3:1]->[Pt+2](<-[NH3:2])(<-[Cl-:3])<-[Cl-:4]', 'SP')
    trans = mace.Complex('[NH3:1]->[Pt+2](<-[Cl-:2])(<-[NH3:3])<-[Cl-:4]', 'SP')
    assert cis.GetIUPACDescriptor()['descriptor'] == 'SP-4-2'
    assert trans.GetIUPACDescriptor()['descriptor'] == 'SP-4-1'


def test_square_planar_examples_of_the_red_book():
    # [Mabcd]: SP-4-2, SP-4-3, SP-4-4
    assert descriptors(['[I-:1]', '[Br-:1]', '[Cl-:1]', '[NH3:1]'], '[Pt+2]', 'SP') == \
           ['SP-4-2', 'SP-4-3', 'SP-4-4']
    # [Pt(MeCN)Cl2(py)]: SP-4-1 (chlorides trans) and SP-4-3
    Xs = stereomers(['CC#[N:1]', '[Cl-:1]', '[Cl-:1]', '[n:1]1ccccc1'], '[Pt+2]', 'SP')
    assert sorted(X.GetIUPACDescriptor()['descriptor'] for X in Xs) == ['SP-4-1', 'SP-4-3']
    # acetonitrile precedes pyridine: the duplicate atoms of the triple bond
    assert priorities(Xs[0].GetIUPACDescriptor()) == \
           [('Cl', '1'), ('Cl', '1'), ('N', '2'), ('N', '3')]


#%% Octahedral centres, IR-9.3.3.4 and IR-9.3.4.8

def test_fac_and_mer():
    Xs = stereomers(['[NH3:1]']*3 + ['[Cl-:1]']*3, '[Co+3]', 'OH')
    found = {}
    for X in Xs:
        D = X.GetIUPACDescriptor()
        cl = [item['position'] for item in D['priorities'] if item['element'] == 'Cl']
        # positions 1 and 6, 2 and 4, 3 and 5 are trans
        trans = {1: 6, 6: 1, 2: 4, 4: 2, 3: 5, 5: 3}
        mer = any(trans[i] in cl for i in cl)
        found['mer' if mer else 'fac'] = D['descriptor']
    assert found == {'fac': 'OC-6-22', 'mer': 'OC-6-21'}


RU5 = '[Cl-:{}]->[Ru+2](<-[P:{}](C)(C)c1ccccc1)(<-[C-:{}]#[O+])(<-[H-:{}])' \
      '(<-[P:{}](C)(C)c1ccccc1)<-[P:{}](C)(C)c1ccccc1'

def test_example_5_of_IR_9_3_4_8():
    # [Ru(CO)ClH(PMe2Ph)3]: positions 1-6 = Cl, P, C, H, P, P
    X = mace.Complex(RU5.format(1, 2, 3, 4, 5, 6), 'OH')
    D = X.GetIUPACDescriptor()
    assert D['descriptor'] == 'OC-6-24-A' and D['status'] == 'assigned'
    assert priorities(D) == [('C', '3'), ('Cl', '1'), ('H', '4'), ('P', '2'), ('P', '2'), ('P', '2')]
    # positions 3 and 5 exchanged: the mirror image
    Y = mace.Complex(RU5.format(1, 2, 5, 4, 3, 6), 'OH')
    assert Y.GetIUPACDescriptor()['descriptor'] == 'OC-6-24-C'
    assert X.IsEnantiomer(Y)


def test_example_4_of_IR_9_3_4_8():
    # [CoBr2(en)(NH3)2]+: OC-6-32-C is one of the stereomers; the donor
    # atoms of ethane-1,2-diamine have equal unprimed numbers
    Xs = stereomers([en, '[NH3:1]', '[NH3:1]', '[Br-:1]', '[Br-:1]'], '[Co+3]', 'OH')
    assert sorted(X.GetIUPACDescriptor()['descriptor'] for X in Xs) == \
           ['OC-6-13', 'OC-6-22', 'OC-6-32-A', 'OC-6-32-C']
    assert sorted(item['priority'] for item in Xs[0].GetIUPACDescriptor()['priorities']) == \
           ['1', '1', '2', '2', '3', '3']


def test_example_of_IR_9_3_3_4():
    # [Cr(AsPh3)(CO)2(NCMe)2(NO)]+: OC-6-43 exists
    ligands = ['[As:1](c1ccccc1)(c1ccccc1)c1ccccc1', '[C-:1]#[O+]', '[C-:1]#[O+]',
               'CC#[N:1]', 'CC#[N:1]', '[N:1]=O']
    found = descriptors(ligands, '[Cr]', 'OH')
    assert 'OC-6-43-A' in found and 'OC-6-43-C' in found
    assert len(found) == len(set(found)) == 8


def test_enantiomers_and_achiral_stereomers():
    cases = [([en, '[NH3:1]', '[NH3:1]', '[Br-:1]', '[Br-:1]'], '[Co+3]'),
             (['[O-:1]C(=O)c1cccc[n:1]1']*2 + ['[Cl-:1]']*2, '[Ru+3]'),
             (['[NH2:1]CC[NH:1]CC[NH2:1]', '[Cl-:1]', '[Br-:1]', '[C-:1]#[O+]'], '[Ru+2]'),
             ([PMe2Ph.format(1)]*3 + ['[Cl-:1]', '[H-:1]', '[C-:1]#[O+]'], '[Ru+2]')]
    for ligands, CA in cases:
        Xs = stereomers(ligands, CA, 'OH')
        Ds = [X.GetIUPACDescriptor() for X in Xs]
        n = 0
        for i, X in enumerate(Xs):
            if not X.IsEnantiomeric():
                assert Ds[i]['chirality_symbol'] is None and Ds[i]['skew_line'] is None
            for j in range(i + 1, len(Xs)):
                if X.IsEnantiomer(Xs[j]):
                    n += 1
                    assert Ds[i]['configuration_index'] == Ds[j]['configuration_index']
                    assert {Ds[i]['chirality_symbol'], Ds[j]['chirality_symbol']} == {'C', 'A'}
        assert n


def test_descriptor_does_not_depend_on_orientation_and_atom_order():
    X = mace.Complex(RU5.format(1, 2, 3, 4, 5, 6), 'OH')
    eq = X._EqOrs['OH']
    for k in range(len(eq[1])):
        Y = relabel(X, {i: eq[i][k] for i in eq})
        assert Y.GetIUPACDescriptor()['descriptor'] == 'OC-6-24-A'
    eq = X._EqOrs['enantOH']
    for k in range(len(eq[1])):
        Y = relabel(X, {i: eq[i][k] for i in eq})
        assert Y.GetIUPACDescriptor()['descriptor'] == 'OC-6-24-C'
    mol = Chem.RenumberAtoms(X.mol, list(range(X.mol.GetNumAtoms()))[::-1])
    Y = mace.Complex(_WriteSmilesInOrder(mol), 'OH')
    assert Y.GetIUPACDescriptor()['descriptor'] == 'OC-6-24-A'


#%% Skew-line convention, IR-9.3.4.11 - IR-9.3.4.13

# The reference configurations follow from the definition (a right-handed
# helix is Delta) and agree with the chirality flags that T-REX
# (KevlishviliGroup/trex, revision 66dc90d) computes for the same positions.
# Positions: 1 +z, 2 +x, 3 +y, 4 -x, 5 -y, 6 -z.
CIS_EN2 = '[NH2:1]1CC[NH2:3]->[Co+3]<-1(<-[Cl-:6])(<-[Cl-:4])1<-[NH2:2]CC[NH2:5]->1'
TRIS_EN = '[NH2:1]1CC[NH2:2]->[Co+3]<-1(<-[NH2:4]2)(<-[NH2:3]CC2)1<-[NH2:5]CC[NH2:6]->1'

@pytest.mark.parametrize('smiles, expected', [(CIS_EN2, 'Lambda'), (TRIS_EN, 'Delta')])
def test_skew_line_symbols(smiles, expected):
    other = {'Delta': 'Lambda', 'Lambda': 'Delta'}[expected]
    X = mace.Complex(smiles, 'OH')
    D = X.GetIUPACDescriptor()
    assert D['skew_line'] == expected
    assert D['chirality_symbol'] in ('C', 'A')
    assert expected in D['text']
    # invariant under rotation
    eq = X._EqOrs['OH']
    for k in range(len(eq[1])):
        Y = relabel(X, {i: eq[i][k] for i in eq})
        assert Y.GetIUPACDescriptor()['skew_line'] == expected
    # reversed on reflection
    eq = X._EqOrs['enantOH']
    for k in range(len(eq[1])):
        Y = relabel(X, {i: eq[i][k] for i in eq})
        E = Y.GetIUPACDescriptor()
        assert E['skew_line'] == other
        assert {E['chirality_symbol'], D['chirality_symbol']} == {'C', 'A'}


def test_skew_line_only_for_supported_classes():
    # trans-bis(bidentate): the lines are parallel
    Xs = stereomers([en, en, '[Cl-:1]', '[Cl-:1]'], '[Co+3]', 'OH')
    found = sorted(str(X.GetIUPACDescriptor()['skew_line']) for X in Xs)
    assert found == ['Delta', 'Lambda', 'None']
    # a single pincer ligand gets no Delta/Lambda
    ligands = ['C[S:1]CC[NH:1]CC[S:1]C', '[H-:1]', '[H-:1]', '[P:1](C)(C)C']
    for X in stereomers(ligands, '[Ru+2]', 'OH'):
        assert X.GetIUPACDescriptor()['skew_line'] is None
    # square-planar
    X = stereomers([en, en], '[Pt+2]', 'SP')[0]
    assert X.GetIUPACDescriptor()['skew_line'] is None


#%% Priming convention, IR-9.3.5.3

def test_bis_tridentate_examples_1_to_3():
    # iminodiacetate: sym-fac OC-6-1'1', unsym-fac OC-6-2'1' (chiral), mer OC-6-11'
    ida = '[O-:1]C(=O)C[NH:1]CC(=O)[O-:1]'
    Xs = stereomers([ida, ida], '[Co+3]', 'OH')
    assert sorted(X.GetIUPACDescriptor()['descriptor'] for X in Xs) == \
           ["OC-6-1'1'", "OC-6-11'", "OC-6-2'1'-A", "OC-6-2'1'-C"]
    D = Xs[0].GetIUPACDescriptor()
    assert priorities(D) == [('N', '2'), ('N', "2'"), ('O', '1'), ('O', '1'), ('O', "1'"), ('O', "1'")]
    # without primes two of the configurations would not differ
    assert len(set(X.GetIUPACDescriptor()['descriptor'].replace("'", '')[:8] for X in Xs)) == 2


def test_linear_tetradentate_examples_4_to_6():
    # ends of the ligand precede the inner donor atoms, as in the Red Book
    ligands = ['C[S:1]CC[NH:1]CC[NH:1]CC[S:1]C', '[NH3:1]', '[NH3:1]']
    Xs = stereomers(ligands, '[Co+3]', 'OH')
    Ds = [X.GetIUPACDescriptor() for X in Xs]
    assert sorted(D['descriptor'] for D in Ds) == \
           ["OC-6-1'3-A", "OC-6-1'3-C", "OC-6-2'2", 'OC-6-32-A', 'OC-6-32-C']
    assert priorities(Ds[0]) == [('N', '2'), ('N', "2'"), ('N', '3'), ('N', '3'), ('S', '1'), ('S', "1'")]
    # Example 5: the other half primed would give OC-6-2'3
    assert [D['primes_by_convention'] for D in Ds if D['configuration_index'] == '32'] == [True, True]
    assert [D['primes_by_convention'] for D in Ds if D['configuration_index'] != '32'] == [False]*3


def test_symmetric_arms_with_one_donor_atom_get_no_primes():
    for ligands in ([en, '[NH3:1]', '[NH3:1]', '[Br-:1]', '[Br-:1]'],
                    ['[NH2:1]CC[NH:1]CC[NH2:1]', '[Cl-:1]', '[Cl-:1]', '[Cl-:1]'],
                    ['[NH2:1]CC[N:1](CC[NH2:1])CC[NH2:1]', '[Cl-:1]', '[Cl-:1]']):
        for X in stereomers(ligands, '[Co+3]', 'OH'):
            D = X.GetIUPACDescriptor()
            assert not [item for item in D['priorities'] if "'" in item['priority']]


#%% Priority numbers

def test_delocalized_donor_atoms_are_equivalent():
    # acetylacetonate and a carboxylate bound by both oxygens
    for ligands, CA in ((['CC(=[O:1])C=C(C)[O-:1]']*3, '[Fe+3]'),
                        (['CC(=[O:1])[O-:1]']*2 + ['[P:1](C)(C)C']*2, '[Ru+2]')):
        for X in stereomers(ligands, CA, 'OH'):
            D = X.GetIUPACDescriptor()
            assert len(set(item['priority'].rstrip("'") for item in D['priorities']
                           if item['element'] == 'O')) == 1
    # N-heterocyclic carbene
    X = stereomers(['CN1C=CN(C)[C:1]1']*2 + ['[Cl-:1]']*2, '[Pd+2]', 'SP')[0]
    assert priorities(X.GetIUPACDescriptor()) == [('C', '2'), ('C', '2'), ('Cl', '1'), ('Cl', '1')]


def test_ligands_differing_in_configuration_are_not_ranked():
    # (R)- and (S)-propane-1,2-diamine: CIP rule 5 would be needed
    ligands = ['C[C@H]([NH2:1])C[NH2:1]', 'C[C@@H]([NH2:1])C[NH2:1]', '[Cl-:1]', '[Cl-:1]']
    X = stereomers(ligands, '[Co+3]', 'OH')[0]
    D = X.GetIUPACDescriptor()
    assert D['status'] == 'unresolved' and 'rules 3-5' in D['reason']
    assert D['polyhedral_symbol'] == 'OC-6' and D['text'].startswith('OC-6 ')
    assert D['configuration_index'] is None and D['descriptor'] is None
    assert D['chirality_symbol'] is None and D['skew_line'] is None
    # the known parts are kept
    assert len(D['priorities']) == 6
    assert sorted(item['label'] for item in D['ligands']) == ['R', 'S']
    # two ligands of the same configuration are ranked
    ligands[1] = ligands[0]
    for X in stereomers(ligands, '[Co+3]', 'OH'):
        D = X.GetIUPACDescriptor()
        assert D['status'] == 'assigned'
        assert [item['label'] for item in D['ligands']] == ['S', 'S']
        for item in D['ligands']:
            assert item['elements'] == ['C']


def test_ligand_descriptors_refer_to_output_numbers():
    ligands = ['C[C@H]([NH2:1])C[NH2:1]', '[O-:1]C(=O)/C=C/C', '[Cl-:1]']
    X = stereomers(ligands, '[Pt+2]', 'SP')[0]
    X.AddConformers(numConfs = 5, randomSeed = 1) # one attempt can fail on RDKit 2020.09
    assert X.GetNumConformers()
    D = X.GetIUPACDescriptor(0)
    assert D['verified'] is True
    symbols, coords = X.GetOutputAtoms(0)
    assert sorted(item['label'] for item in D['ligands']) == ['E', 'S']
    for item in D['ligands'] + [{'atoms': [i['atom']], 'elements': [i['element']]} for i in D['priorities']]:
        assert [symbols[n] for n in item['atoms']] == item['elements']
    assert [item['atom'] for item in D['priorities']] == [1, 2, 3, 4]


def test_configuration_relative_to_the_polyhedron_is_reported():
    # Ru(PNP)H2(PMe3): the nine states get five different descriptors, the
    # N-H configuration is not a CIP stereocentre
    ligands = ['C[P:1](C)CC[NH:1]CC[P:1](C)C', '[H-:1]', '[H-:1]', '[P:1](C)(C)C']
    Xs = stereomers(ligands, '[Ru+2]', 'OH', regime = 'all')
    assert len(Xs) == 9
    Ds = [X.GetIUPACDescriptor() for X in Xs]
    assert len(set(D['descriptor'] for D in Ds)) < 9
    for D in Ds:
        assert D['status'] == 'incomplete' and D['unlabelled_atoms']
        assert 'relative to the coordination polyhedron' in D['reason']
        assert D['descriptor'].startswith('OC-6-')


def test_thioether_arms_of_opposite_configuration():
    # Ru(SNS)H2(PMe3): S atoms of equal configuration do not disturb the
    # descriptor, for (R)- and (S)-S the order of the arms is not known
    ligands = ['C[S:1]CC[NH:1]CC[S:1]C', '[H-:1]', '[H-:1]', '[P:1](C)(C)C']
    Ds = [X.GetIUPACDescriptor() for X in stereomers(ligands, '[Ru+2]', 'OH', regime = 'all')]
    assert len(Ds) == 36
    assert sorted(set(D['status'] for D in Ds)) == ['incomplete', 'unresolved']
    assert all(('rules 3-5' in D['reason']) == (D['status'] == 'unresolved') for D in Ds)


#%% Isotopes

def test_isotopes_of_donor_atoms_are_kept():
    Xs = stereomers(['[15NH3:1]', '[NH3:1]', '[Cl-:1]', '[Cl-:1]'], '[Pt+2]', 'SP')
    assert len(Xs) == 2
    for X in Xs:
        masses = sorted(a.GetIsotope() // 100 for a in X.mol.GetAtoms() if a.GetSymbol() == 'N')
        assert masses == [0, 15]
        D = X.GetIUPACDescriptor()
        # the heavier isotope precedes (CIP rule 2)
        assert priorities(D) == [('Cl', '1'), ('Cl', '1'), ('N', '2'), ('N', '3')]
    assert sorted(X.GetIUPACDescriptor()['descriptor'] for X in Xs) == ['SP-4-1', 'SP-4-3']
    # without the isotope
    assert descriptors(['[NH3:1]', '[NH3:1]', '[Cl-:1]', '[Cl-:1]'], '[Pt+2]', 'SP') == ['SP-4-1', 'SP-4-2']


def test_deuteride_is_not_a_hydride(tmp_path):
    PMe3 = '[P:1](C)(C)C'
    assert len(stereomers(['[H-:1]']*3 + [PMe3]*3, '[Ir+3]', 'OH')) == 2
    Xs = stereomers(['[2H-:1]', '[H-:1]', '[H-:1]'] + [PMe3]*3, '[Ir+3]', 'OH')
    assert len(Xs) == 3
    X = Xs[0]
    assert priorities(X.GetIUPACDescriptor())[:3] == [('H', '2'), ('H', '3'), ('H', '3')]
    X.AddConformer(randomSeed = 3)
    X.ToXYZ(str(tmp_path / 'D.xyz'), 0)
    Y = mace.ComplexFromXYZFile(str(tmp_path / 'D.xyz'))
    assert Y.IsEqual(X)
    assert sorted(a.GetIsotope() // 100 for a in Y.mol.GetAtoms() if a.GetSymbol() == 'H') == [0, 0, 2]
    assert Y.GetIUPACDescriptor()['descriptor'] == X.GetIUPACDescriptor()['descriptor']
    # a labelled SMILES of the package is read back
    Z = mace.Complex(mace.MolToSmiles(X.mol), 'OH')
    assert Z.IsEqual(X)


#%% Unsupported complexes

def test_unsupported_complexes():
    X = mace.ComplexFromLigands(['[Cl-:1]']*2, '[Ag+]', 'SAN')
    D = X.GetIUPACDescriptor()
    assert D['status'] == 'unsupported' and D['descriptor'] is None and 'SAN' in D['reason']
    X = mace.ComplexFromLigands(['[Cl-:1]', '[Cl-:1]', '[NH3:1]', '[*:1]([CH2])[CH2]'], '[Pt+2]', 'SP')
    D = X.GetStereomers('CA')[0].GetIUPACDescriptor()
    assert D['status'] == 'unsupported' and 'haptic' in D['reason']
    # positions are not defined
    X = mace.ComplexFromLigands(['[NH3:1]', '[NH3:1]', '[Cl-:1]', '[Cl-:1]'], '[Pt+2]', 'SP')
    D = X.GetIUPACDescriptor()
    assert D['status'] == 'unresolved' and D['polyhedral_symbol'] == 'SP-4'
    assert D['descriptor'] is None and len(D['priorities']) == 4


#%% Tetrahedral and five-coordinate centres

FIVE = ['[F-:1]', '[Cl-:1]', '[Br-:1]', '[I-:1]', '[NH3:1]']


def check_mirror_images(Xs):
    '''Enantiomers have the same index and opposite symbols, achiral
    stereomers have no symbol, and no two stereomers share a descriptor'''
    Ds = [X.GetIUPACDescriptor() for X in Xs]
    assert all(D['status'] == 'assigned' for D in Ds)
    assert len(set(D['descriptor'] for D in Ds)) == len(Ds)
    for i, X in enumerate(Xs):
        if not X.IsEnantiomeric():
            assert Ds[i]['chirality_symbol'] is None
        for j in range(i):
            if X.IsEnantiomer(Xs[j]):
                assert Ds[i]['configuration_index'] == Ds[j]['configuration_index']
                assert {Ds[i]['chirality_symbol'], Ds[j]['chirality_symbol']} in ({'C', 'A'}, {'R', 'S'})

    return Ds


def test_tetrahedral_centre_IR_9_3_4_2():
    # positions of the tetrahedron: 1 (+,+,+), 2 (+,-,-), 3 (-,+,-), 4 (-,-,+).
    # Seen from the side opposite to position 4, positions 1, 2, 3 follow
    # anticlockwise
    X = mace.ComplexFromLigands(['[I-:1]', '[Br-:2]', '[Cl-:3]', '[F-:4]'], '[Zn+2]', 'TET')
    D = X.GetIUPACDescriptor()
    assert D['descriptor'] == 'T-4-S' and D['configuration_index'] is None
    assert D['chirality_symbol'] == 'S' and D['skew_line'] is None
    X = mace.ComplexFromLigands(['[I-:1]', '[Br-:3]', '[Cl-:2]', '[F-:4]'], '[Zn+2]', 'TET')
    assert X.GetIUPACDescriptor()['descriptor'] == 'T-4-R'
    assert descriptors(FIVE[:4], '[Zn+2]', 'TET') == ['T-4-R', 'T-4-S']
    # two equal ligands: achiral
    assert descriptors(['[Cl-:1]'] + FIVE[:3], '[Zn+2]', 'TET') == ['T-4']
    check_mirror_images(stereomers(['[NH2:1]CC(=O)[O-:1]']*2, '[Zn+2]', 'TET'))


def test_trigonal_bipyramid_IR_9_3_3_6():
    # tricarbonylbis(triphenylphosphane)iron, phosphanes on the axis
    found = descriptors(['[C-:1]#[O+]']*3 + [PMe2Ph.format(1)]*2, '[Fe]', 'TBP')
    assert found == ['TBPY-5-11', 'TBPY-5-12', 'TBPY-5-22']
    X = mace.ComplexFromLigands([PMe2Ph.format(1), PMe2Ph.format(5), '[C-:2]#[O+]', '[C-:3]#[O+]',
                                 '[C-:4]#[O+]'], '[Fe]', 'TBP')
    assert X.GetIUPACDescriptor()['descriptor'] == 'TBPY-5-11'
    # [Mabcde]: b and e on the axis (positions 1 and 5)
    X = mace.ComplexFromLigands(['[Br-:1]', '[NH3:5]', '[I-:2]', '[Cl-:3]', '[F-:4]'], '[Fe+3]', 'TBP')
    D = X.GetIUPACDescriptor()
    assert D['configuration_index'] == '25'
    # IR-9.3.4.5: seen from the axial atom of the higher priority (position 1,
    # +z), the equatorial positions 2, 3, 4 follow anticlockwise
    assert D['descriptor'] == 'TBPY-5-25-A'
    X = mace.ComplexFromLigands(['[Br-:1]', '[NH3:5]', '[I-:2]', '[Cl-:4]', '[F-:3]'], '[Fe+3]', 'TBP')
    assert X.GetIUPACDescriptor()['descriptor'] == 'TBPY-5-25-C'
    # the view is from the other side if the better axial atom is below
    X = mace.ComplexFromLigands(['[NH3:1]', '[Br-:5]', '[I-:2]', '[Cl-:3]', '[F-:4]'], '[Fe+3]', 'TBP')
    assert X.GetIUPACDescriptor()['descriptor'] == 'TBPY-5-25-C'
    Ds = check_mirror_images(stereomers(FIVE, '[Fe+3]', 'TBP'))
    assert len(Ds) == 20 and len(set(D['configuration_index'] for D in Ds)) == 10
    check_mirror_images(stereomers([en, '[Cl-:1]', '[Br-:1]', '[I-:1]'], '[Fe+3]', 'TBP'))


def test_square_pyramid_IR_9_3_3_5():
    # dibromidotris[di-tert-butyl(phenyl)phosphane]palladium: apical bromide
    found = descriptors(['[Br-:1]']*2 + [PMe2Ph.format(1)]*3, '[Pd+2]', 'SPY')
    assert found == ['SPY-5-12', 'SPY-5-21', 'SPY-5-22']
    X = mace.ComplexFromLigands(['[Br-:1]', '[Br-:2]', PMe2Ph.format(3), PMe2Ph.format(4),
                                 PMe2Ph.format(5)], '[Pd+2]', 'SPY')
    assert X.GetIUPACDescriptor()['descriptor'] == 'SPY-5-12'
    # Example 1: apex 4, base 1, 2, 1, 3 with the atoms 1 trans to 2 and 3
    X = mace.ComplexFromLigands(['[NH3:1]', '[I-:2]', '[I-:3]', '[Br-:4]', '[Cl-:5]'], '[Fe+3]', 'SPY')
    assert X.GetIUPACDescriptor()['configuration_index'] == '43'
    # IR-9.3.4.6: seen from the apex (position 1, +z) the basal positions
    # 2, 3, 4, 5 follow anticlockwise
    X = mace.ComplexFromLigands(['[NH3:1]', '[I-:2]', '[Br-:3]', '[Cl-:4]', '[F-:5]'], '[Fe+3]', 'SPY')
    assert X.GetIUPACDescriptor()['descriptor'] == 'SPY-5-53-A'
    X = mace.ComplexFromLigands(['[NH3:1]', '[I-:2]', '[Br-:5]', '[Cl-:4]', '[F-:3]'], '[Fe+3]', 'SPY')
    assert X.GetIUPACDescriptor()['descriptor'] == 'SPY-5-53-C'
    Ds = check_mirror_images(stereomers(FIVE, '[Fe+3]', 'SPY'))
    assert len(Ds) == 30
    Ds = check_mirror_images(stereomers([en, en, '[Cl-:1]'], '[Cu+2]', 'SPY'))
    assert sorted(D['descriptor'] for D in Ds) == ["SPY-5-12'", "SPY-5-2'2-A", "SPY-5-2'2-C"]


@pytest.mark.parametrize('ligands,CA,geom', [
    (FIVE[:4], '[Zn+2]', 'TET'), (FIVE, '[Fe+3]', 'TBP'), (FIVE, '[Fe+3]', 'SPY'),
    ([en, '[Cl-:1]', '[Br-:1]', '[I-:1]'], '[Fe+3]', 'TBP'),
])
def test_other_polyhedra_do_not_depend_on_orientation_and_are_verified(ligands, CA, geom):
    for n, X in enumerate(stereomers(ligands, CA, geom)[:6]):
        D = X.GetIUPACDescriptor()
        for k in range(len(X._EqOrs[geom][1])):
            perm = {num: X._EqOrs[geom][num][k] for num in X._DAs.values()}
            assert relabel(X, perm).GetIUPACDescriptor()['descriptor'] == D['descriptor']
        mirror = {num: X._EqOrs['enant' + geom][num][0] for num in X._DAs.values()}
        E = relabel(X, mirror).GetIUPACDescriptor()
        if D['chirality_symbol']:
            assert E['configuration_index'] == D['configuration_index']
            assert E['chirality_symbol'] != D['chirality_symbol']
        with warnings.catch_warnings():
            warnings.simplefilter('ignore')
            X.AddConformers(numConfs = 3, randomSeed = 1)
        assert X.GetNumConformers()
        assert X.GetIUPACDescriptor(0)['verified'] is True


#%% Verification against coordinates

def test_descriptor_is_verified_against_conformer():
    X = mace.Complex(CIS_EN2, 'OH')
    X.AddConformer(randomSeed = 7)
    D = X.GetIUPACDescriptor(0)
    assert D['verified'] is True and D['skew_line'] == 'Lambda'
    assert 'verified' not in X.GetIUPACDescriptor()
    # the mirror image of the conformer does not have the intended configuration
    conf = X.mol3Dx.GetConformer(0)
    for i in range(X.mol3Dx.GetNumAtoms()):
        p = conf.GetAtomPosition(i)
        conf.SetAtomPosition(i, (-p.x, p.y, p.z))
    assert X.GetIUPACDescriptor(0)['verified'] is False


#%% Outputs

def test_xyz_file_keeps_the_descriptors(tmp_path):
    X = mace.Complex(RU5.format(1, 2, 3, 4, 5, 6), 'OH')
    X.AddConformer(randomSeed = 2)
    path = str(tmp_path / 'Ru.xyz')
    X.ToXYZ(path, 0)
    info = json.loads(open(path).read().splitlines()[1])
    assert info['iupac']['descriptor'] == 'OC-6-24-A'
    assert info['iupac']['verified'] is True
    assert info['iupac']['reference'].startswith('IUPAC Recommendations 2005')
    Y = mace.ComplexFromXYZFile(path)
    assert Y.GetIUPACDescriptor()['descriptor'] == 'OC-6-24-A'
    Y.ToXYZ(str(tmp_path / 'Ru2.xyz'), 0)
    assert open(path).read() == open(tmp_path / 'Ru2.xyz').read()
    # legacy numbering writes the previous comment line
    X.numbering = 'legacy'
    assert 'iupac' not in json.loads(X.ToXYZBlock(0).splitlines()[1])


def test_search_records_and_table():
    X = mace.ComplexFromLigands([en, en, '[Cl-:1]', '[Cl-:1]'], '[Co+3]', 'OH')
    search = X.FindStereomers(regime = 'CA', dropEnantiomers = False, numConfs = 1)
    # the search also lists the stereomers with a chelate ring in trans positions
    records = [r for r in search.records if not r['rule_flags']]
    assert sorted(r['iupac'] for r in records) == ["OC-6-12'", "OC-6-2'2-A", "OC-6-2'2-C"]
    assert sorted(str(r['skew_line']) for r in records) == ['Delta', 'Lambda', 'None']
    assert [r['skew_line'] for r in search.records if r['rule_flags']] == [None, None]
    assert all(r['iupac_status'] == 'assigned' and r['iupac_reason'] is None for r in search.records)
    table = search.GetTable().splitlines()
    assert table[0].split()[:2] == ['#', 'IUPAC']
    assert "OC-6-2'2-A Delta" in search.GetTable()


def test_cli_tables_and_file_names(monkeypatch, capsys, tmp_path):
    argv = [tmp_path, '--name', 'Co', '--geom', 'OH', '--CA', '[Co+3]',
            '--ligands', en, en, '[Cl-:1]', '[Cl-:1]',
            '--regime', 'CA', '--num-confs', '1', '--get-enantiomers', '--iupac-suffix']
    monkeypatch.setattr(sys, 'argv', ['epic-mace'] + [str(_) for _ in argv])
    cli.main()
    out = capsys.readouterr().out
    assert "OC-6-2'2-A Delta" in out and "OC-6-12'" in out
    isomers = list(csv.DictReader(open(tmp_path / 'Co_isomers.csv')))
    assert list(isomers[0])[:4] == ['name', 'iso', 'iupac', 'skew_line']
    assert sorted(row['iupac'] for row in isomers) == ["OC-6-12'", "OC-6-2'2-A", "OC-6-2'2-C"]
    assert all(row['iupac_status'] == 'assigned' for row in isomers)
    for row in isomers:
        assert row['file'].endswith(f'_iso{row["iso"]}_{row["iupac"].replace(chr(39), "p")}.xyz')
        assert (tmp_path / row['file']).exists()
    conformers = list(csv.DictReader(open(tmp_path / 'Co_conformers.csv')))
    assert all(row['iupac_verified'] == 'True' for row in conformers)
    # the names of the files do not change by default
    argv = argv[:-1]
    argv[2] = 'Co2'
    monkeypatch.setattr(sys, 'argv', ['epic-mace'] + [str(_) for _ in argv])
    cli.main()
    capsys.readouterr()
    assert (tmp_path / 'Co2' / 'Co2_iso0.xyz').exists()
