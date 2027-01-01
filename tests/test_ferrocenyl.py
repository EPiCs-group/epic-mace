'''Metallocene units inside ligands: notation, template, planar chirality'''

import numpy as np
import pytest
from rdkit import Chem

from mace import (AddSubsToMol, Complex, ComplexFromLigands, ComplexFromMol, ComplexFromXYZFile,
                  MolFromSmiles, MolToSmiles)
from mace import _sandwich


Cl = ['[Cl-:3]', '[Cl-:4]']
Dmpf = 'C[P:1](C)[C-]1(->[Fe+2]<-[C-]2([P:2](C)C)C=CC=C2)C=CC=C1'
# 1,2-disubstituted, as in Josiphos; {t}: chiral tag of the ring, {c}: of the carbon
Josi = 'C[P:1](C)[C{t}-]1(->[Fe+2]<-[CH-]2C=CC=C2)C=CC=C1[C{c}](C)[P:2](C)C'


def _Josi(t = '', c = ''):
    return Josi.format(t = t, c = c + 'H')


def _Pd(ligand):
    return ComplexFromLigands([ligand] + Cl, '[Pd+2]', 'SP')


def _CheckUnit(X, confId, height = 1.65):
    '''Distances from the metal to the rings, parallel rings, C-C bonds'''
    pos = X.mol3D.GetConformer(confId).GetPositions()
    assert len(X._sandwiches) >= 1
    for unit in X._sandwiches:
        normals = []
        for ring in unit.rings:
            v = pos[ring] - pos[unit.metal]
            assert np.linalg.norm(v.mean(axis = 0)) == pytest.approx(height, abs = 0.03)
            bonds = np.linalg.norm(v - np.roll(v, 1, axis = 0), axis = 1)
            assert bonds == pytest.approx(1.42, abs = 0.04)
            normals.append(v.mean(axis = 0)/np.linalg.norm(v.mean(axis = 0)))
        assert np.dot(*normals) < -np.cos(np.radians(8))


# notation

@pytest.mark.parametrize('ligand', [
    'C[P:1](C)[c-]1(->[Fe+2]<-[c-]2([P:2](C)C)cccc2)cccc1',
    'C[P:1](C)[C-]1C=CC=C1.C[P:2](C)[c-]1cccc1.[Fe+2]',
    'C[P:1](C)C1=C[CH-]C=C1.C[P:2](C)c1c[cH-]cc1.[Fe+2]',
    'C[P:1](C)[C]1[CH][CH][CH][CH]1.C[P:2](C)[C]1[CH][CH][CH][CH]1.[Fe]',
    'C[P:1](C)C12C3C4C5C1[Fe]23451678C9C6C7C8C19[P:2](C)C',
    'C[P:1](C)C1([Fe]C2C=CC([P:2](C)C)=C2)C=CC=C1',
])
def test_NotationsAreEquivalent(ligand):
    X, ref = _Pd(ligand), _Pd(Dmpf)
    assert MolToSmiles(X.mol) == MolToSmiles(ref.mol)
    assert X.IsEqual(ref)
    assert Chem.GetFormalCharge(X.mol) == 0
    assert X.mol3D.GetNumAtoms() == ref.mol3D.GetNumAtoms() == 37 + 3


def test_NormalFormIsStable():
    smiles = MolToSmiles(MolFromSmiles(_Josi('@', '@')))
    assert MolToSmiles(MolFromSmiles(smiles)) == smiles


def test_ComplexFromMolNormalises():
    smiles = '[Pd+2](<-[Cl-:3])(<-[Cl-:4])(<-[P:1](C)(C)C)<-[P:2](C)(C)[C-]1(->[Fe+2]<-[CH-]2C=CC=C2)C=CC=C1'
    mol = Chem.MolFromSmiles(smiles)
    X = ComplexFromMol(mol, 'SP')
    assert X.IsEqual(Complex(smiles, 'SP'))
    assert len(_sandwich._FindUnits(X.mol)) == 1


def test_ChargeOfTheUnit():
    X = _Pd(Dmpf.replace('[Fe+2]', '[Co+3]'))
    assert Chem.GetFormalCharge(X.mol) == 1


@pytest.mark.parametrize('smiles, message', [
    ('C[P:1](C)[c-]1(->[Fe+2]<-[cH-]2cccc2)ccc2ccccc12', 'indenyl'),
    ('[CH-]1C=CC=C1.[CH-]1C=CC=C1.[Fe+2].[CH-]1C=CC=C1.[CH-]1C=CC=C1.[Fe+2]', 'which rings'),
    ('C[P:1](C)C1(C)C=CC=C1[Fe]C1C=CC=C1', 'only one'),
])
def test_RefusedNotation(smiles, message):
    with pytest.raises(ValueError, match = message):
        MolFromSmiles(smiles)


def test_TwoMetalsAreStillRefused():
    with pytest.raises(ValueError, match = 'several acceptors'):
        ComplexFromLigands(['C[P:1](C)C[P:2](C)->[Pd+2]<-[Cl-]', '[Cl-:3]', '[Cl-:4]'], '[Pd+2]', 'SP')


def test_FerroceneAloneExplains():
    with pytest.raises(ValueError, match = 'haptic'):
        Complex('[CH-]1C=CC=C1.[CH-]1C=CC=C1.[Fe+2]', 'SAN')


# template

@pytest.mark.parametrize('metal, height', [('[Fe+2]', 1.65), ('[Ru+2]', 1.82)])
def test_Template(metal, height):
    X = _Pd(Dmpf.replace('[Fe+2]', metal))
    ids = X.AddConformers(5, randomSeed = 1)
    assert len(ids) == 5
    for i in ids:
        _CheckUnit(X, i, height)


def test_MonodentateLigandsHaveNoContacts():
    '''The free ring of a unit is seen by the force field'''
    L = 'C[P:{}](C)[C@-]1(->[Fe+2]<-[CH-]2C=CC=C2)C=CC=C1C'
    X = ComplexFromLigands([L.format(1), L.format(2)] + Cl, '[Pd+2]', 'SP')
    ids = X.AddConformers(5, randomSeed = 1)
    assert len(ids) == 5
    for i in ids:
        assert X._FindShortContact(i) is None
        _CheckUnit(X, i)


def test_RingsRotate():
    X = ComplexFromLigands(['C[P:1](C)[C-]1(->[Fe+2]<-[C-]2(C(C)(C)C)C=CC=C2)C=CC=C1', '[Cl-:2]'] + Cl,
                           '[Pd+2]', 'SP')
    ids = X.AddConformers(12, randomSeed = 1)
    unit = X._sandwiches[0]
    subs = [_sandwich._Substituted(X.mol, unit, ring)[0] for ring in unit.rings]
    twists = []
    for i in ids:
        pos = X.mol3D.GetConformer(i).GetPositions()
        a, b = (pos[idx] - pos[ring].mean(axis = 0) for idx, ring in zip(subs, unit.rings))
        twists.append(np.degrees(np.arccos(np.dot(a, b)/np.linalg.norm(a)/np.linalg.norm(b))))
    assert max(twists) - min(twists) > 30


def test_Files(tmp_path):
    X = _Pd(_Josi('@', '@'))
    X.AddConformer(randomSeed = 1)
    path = str(tmp_path / 'x.xyz')
    X.ToXYZ(path)
    Y = ComplexFromXYZFile(path)
    assert Y.IsEqual(X) and Y.GetFamilyCode() == X.GetFamilyCode()
    assert Y.Optimize(0) == 0
    assert Y.GetConfEnergy(0) == pytest.approx(X.GetConfEnergy(0), abs = 0.5)
    _CheckUnit(Y, 0)


@pytest.mark.parametrize('engine', ['coordMap', 'boundsMatrix'])
def test_ConstrainedEmbedding(engine):
    core = _Pd(_Josi('@', '@'))
    core.AddConformer(randomSeed = 1)
    ligand = _Josi('@', '@').replace('C[P:1](C)', 'CC[P:1](CC)')
    X = _Pd(ligand)
    # C[P:1](C) is a part of CC[P:1](CC)
    assert X.AddConstrainedConformer(core, 0, engine = engine, maxAttempts = 20) != -1
    _CheckUnit(X, X._GetConfIds()[0])


# planar chirality

def test_AllStereomers():
    X = _Pd(_Josi())
    Xs = X.GetStereomers(dropEnantiomers = False)
    labels = sorted(X.GetIUPACDescriptor()['text'].split()[1] for X in Xs)
    assert len(Xs) == 4 and len(set(labels)) == 4
    assert len(X.GetStereomers()) == 2
    for i, A in enumerate(Xs):
        assert A.IsEnantiomeric()
        assert sum(A.IsEnantiomer(B) for B in Xs) == 1
        assert sum(A.IsEqual(B) for B in Xs) == 1
        code = A.GetStereoInfo()['mirror_code']
        assert [B.GetFamilyCode() for B in Xs if A.IsEnantiomer(B)] == [code]


def test_FaceIn3D():
    '''Chiral tags of the ring agree with the coordinates'''
    for t in ('@', '@@'):
        for c in ('@', '@@'):
            X = _Pd(_Josi(t, c))
            assert X.AddConformer(randomSeed = 1) != -1
            pos = X.mol3D.GetConformer(0).GetPositions()
            n = 0
            for atom in X.mol3D.GetAtoms():
                tag = atom.GetChiralTag()
                if tag == Chem.ChiralType.CHI_UNSPECIFIED:
                    continue
                a, b, c_, d = (pos[bond.GetOtherAtomIdx(atom.GetIdx())] for bond in atom.GetBonds())
                V = np.dot(a - d, np.cross(b - d, c_ - d))
                assert (V > 0) == (tag == Chem.ChiralType.CHI_TETRAHEDRAL_CCW)
                n += 1
            assert n == 3


def test_FixedFaceIsKept():
    faces = set()
    for t in ('@', '@@'):
        Xs = _Pd(_Josi(t)).GetStereomers(dropEnantiomers = False)
        assert len(Xs) == 2 # the carbon atom only
        found = {label['label'] for X in Xs for label in X.GetIUPACDescriptor()['ligands']
                 if label['label'] in ('Rp', 'Sp')}
        assert len(found) == 1
        faces |= found
    assert faces == {'Rp', 'Sp'}


def test_WritingDoesNotChangeTheFace():
    '''The same ring written from another atom'''
    A = MolFromSmiles('C[C@-]1(->[Fe+2]<-[CH-]2C=CC=C2)C(P(C)C)=CC=C1')
    B = MolFromSmiles(MolToSmiles(A))
    assert MolToSmiles(A) == MolToSmiles(B)
    mirror = MolFromSmiles('C[C@@-]1(->[Fe+2]<-[CH-]2C=CC=C2)C(P(C)C)=CC=C1')
    assert MolToSmiles(A) != MolToSmiles(mirror)
    # opposite direction around the ring and opposite tag
    same = MolFromSmiles('C[C@@-]1(->[Fe+2]<-[CH-]2C=CC=C2)C=CC=C1P(C)C')
    assert MolToSmiles(A) == MolToSmiles(same)


def test_ContradictingTags():
    good = MolToSmiles(MolFromSmiles('C[C@-]1(->[Fe+2]<-[CH-]2C=CC=C2)C(P(C)C)=CC=C1'))
    mol = MolFromSmiles(good)
    idx = [a.GetIdx() for a in mol.GetAtoms() if a.GetChiralTag() != Chem.ChiralType.CHI_UNSPECIFIED]
    assert len(idx) == 2
    mol.GetAtomWithIdx(idx[0]).InvertChirality()
    with pytest.raises(ValueError, match = 'contradict'):
        _sandwich._NormaliseFaces(mol)


@pytest.mark.parametrize('ligand', [
    'C[P:1](C)[C@-]1(->[Fe+2]<-[CH-]2C=CC=C2)C=CC=C1',              # one substituent
    'C[P:1](C)[C@-]1(->[Fe+2]<-[C-]2([P:2](C)C)C=CC=C2)C=CC=C1',    # one on each ring
    'CP(C)[C@-]1(->[Fe+2]<-[CH-]2C=CC=C2)C=CC=C1P(C)C',             # two equal ones
])
def test_AchiralRings(ligand):
    mol = MolFromSmiles(ligand)
    assert all(a.GetChiralTag() == Chem.ChiralType.CHI_UNSPECIFIED for a in mol.GetAtoms())


def test_FaceRelativeToTheOctahedron():
    '''1,2-diphosphine: the ring points to one of two different axial ligands'''
    L = 'C[P:1](C)[C-]1(->[Fe+2]<-[CH-]2C=CC=C2)C=CC=C1[P:2](C)C'
    assert len(_Pd(L).GetStereomers(dropEnantiomers = False)) == 1
    others = ['[Cl-:3]', '[H-:4]', '[C-:5]#[O+]', '[C-:6]#[O+]']
    X = ComplexFromLigands([L] + others, '[Ru+2]', 'OH')
    # 6 stereomers with a symmetric diphosphine, two faces for each
    assert len(X.GetStereomers(dropEnantiomers = False)) == 12
    assert len(X.GetStereomers()) == 7


def test_Substituents():
    for t in ('@', '@@'):
        core = _Pd(_Josi(t).replace('[CH](C)[P:2]', 'C([1*])[P:2]'))
        X = ComplexFromMol(AddSubsToMol(core.mol, {'R1': MolFromSmiles('[*]C')}), 'SP')
        assert X.IsEqual(_Pd(_Josi(t)))


# Fe1 and the ring C1-C5 (A) of the crystal structure of an (R,R_Fc)-Walphos
# complex, doi 10.1107/S1600536811036506, calculated from the fractional
# coordinates. C1 bears the aryl group, C2 the group CH(CH3)PPh2.
_Walphos = np.array([[4.17, 10.008, 1.073],
                    [6.057, 10.488, 0.306],
                    [6.05, 10.662, 1.739],
                    [5.681, 9.397, 2.315],
                    [5.482, 8.458, 1.261],
                    [5.686, 9.133, 0.029]])


def test_LabelOfACrystalStructure():
    '''The face found in the crystal has the label of the paper, R_Fc'''
    ph = 'c9ccccc9'
    L = f'C[C@@H]([P:2]({ph}){ph})[C{{}}-]1(->[Fe+2]<-[CH-]2C=CC=C2)C=CC=C1c1ccccc1[P:1]({ph}){ph}'
    v = _Walphos[1:] - _Walphos[0]
    crystal = _sandwich._FaceFrom3D(_Walphos, _sandwich._Unit(0, [[1, 2, 3, 4, 5], []]), [1, 2, 3, 4, 5])
    found = {}
    for t in ('@', '@@'):
        X = _Pd(L.format(t))
        labels = [x['label'] for x in X.GetIUPACDescriptor()['ligands']]
        unit = _sandwich._FindUnits(X.mol)[0]
        ring = [ring for ring in unit.rings if len(_sandwich._Substituted(X.mol, unit, ring)) == 2][0]
        # the ring from the atom with the aryl group to that with the alkyl group
        aryl, alkyl = sorted(_sandwich._Substituted(X.mol, unit, ring), key = lambda i: not X.mol.GetAtomWithIdx(
                             _sandwich._Outer(X.mol, unit, ring, i)).GetIsAromatic())
        if ring[(ring.index(aryl) + 1) % 5] != alkyl:
            ring = ring[::-1]
        found[_sandwich._GetFace(X.mol, unit, ring)] = labels
    assert np.linalg.norm(v, axis = 1) == pytest.approx(2.06, abs = 0.04)
    assert 'Rp' in found[crystal] and 'Sp' in found[-crystal]


#%% Cases found in the review

def test_KekuleNotationWithAllBonds():
    ref = MolToSmiles(MolFromSmiles('C[P:1](C)[C-]1C=CC=C1.[CH-]1C=CC=C1.[Fe+2]'))
    for smiles in ('C[P:1](C)C12C3=C4C5=C1[Fe]23451234C5=C1C2=C3C45',
                   'C[P:1](C)C12=C3C4=C5C1[Fe]23451234C5=C1C2=C3C45'):
        assert MolToSmiles(MolFromSmiles(smiles)) == ref


@pytest.mark.parametrize('smiles', ['[Fe](C1CCCC1)C1CCCC1', '[Fe](C1C=CCC1)C1C=CCC1',
                                    'C[P:1](C)C1CCC(C1)[Fe]C1CCCC1'])
def test_OtherRingsAreNotMetallocenes(smiles):
    mol = Chem.MolFromSmiles(smiles, sanitize = False)
    assert _sandwich._NormaliseSandwiches(mol) is mol


def test_BridgedRingsAreRefused():
    with pytest.raises(ValueError, match = 'ansa'):
        MolFromSmiles('C[P:1](C)C1=C[C-]2(CC[C-]3(C=CC=C3)->[Fe+2]<-2)C=C1')
    # three atoms between the rings are accepted
    assert _sandwich._FindUnits(MolFromSmiles('C[P:1](C)C1=C[C-]2(CCC[C-]3(C=CC=C3)->[Fe+2]<-2)C=C1'))


def test_RingCarbonAsDonor():
    '''Cyclometalated ferrocene: the donor carbon stays an anion without H'''
    found = set()
    for ligand in ('C[N:1](C)C[C-]1(->[Fe+2]<-[CH-]2C=CC=C2)C=CC=[C-:2]1',
                   'C[N:1](C)CC1=[C-:2][CH-]C=C1.[CH-]1C=CC=C1.[Fe+2]',
                   'C[N:1](C)CC12C3C4C5[C-:2]1[Fe]23451234C5C1C2C3C45'):
        mol = MolFromSmiles(ligand)
        assert Chem.GetFormalCharge(mol) == -1
        donor = [a for a in mol.GetAtoms() if a.GetAtomMapNum() == 2][0]
        assert (donor.GetFormalCharge(), donor.GetTotalNumHs()) == (-1, 0)
        found.add(MolToSmiles(mol))
    assert len(found) == 1
    X = ComplexFromLigands([ligand, '[Cl-:3]', '[PH3:4]'], '[Pd+2]', 'SP')
    Xs = X.GetStereomers(dropEnantiomers = False)
    assert len(Xs) == 4
    assert sum('p' in Y.GetIUPACDescriptor()['text'] for Y in Xs) == 4
    Xs[0].AddConformers(2, randomSeed = 1)
    assert Xs[0].GetNumConformers() >= 1


def test_LabelsOfTwoChiralRings():
    '''Both rings are planar-chiral: the labels do not depend on the run'''
    X = Complex('C[C@@]12[CH]3[CH]4[CH]5[C@@]16[1P:1](C)(C)->[Pd+2](<-[2P:2](C)(C)[C@]17[CH]8[CH]9[CH]%10'
                '[C@@]1(C)[Fe]493%1058267)(<-[3Cl-:3])<-[4Cl-:4]', 'SP')
    texts = {X.GetIUPACDescriptor()['text'] for i in range(40)}
    assert len(texts) == 1
    Xs = _Pd('C[P:1](C)[C-]1(->[Fe+2]<-[C-]2([P:2](C)C)C=CC=C2C)C=CC=C1C').GetStereomers(dropEnantiomers = False)
    labels = sorted(Y.GetIUPACDescriptor()['text'].split()[-1].replace('Rp', 'R').replace('Sp', 'S')
                    .translate({ord(c): None for c in '0123456789'}) for Y in Xs)
    assert len(Xs) == 4 and labels == ['R,R', 'R,S', 'R,S', 'S,S'] or \
           len(Xs) == 3 and labels == ['R,R', 'R,S', 'S,S']


@pytest.mark.parametrize('tag', ['@', '@@'])
def test_SubstituentOnTheRingOfAFixedCore(tag):
    '''The ring is not chiral in the core: the core is mapped so that its
    coordinates have the face of the complex'''
    Cl3 = ['[Cl-:2]', '[Cl-:3]', '[Cl-:4]']
    core = ComplexFromLigands(['C[P:1](C)[C-]1(->[Fe+2]<-[CH-]2C=CC=C2)C=CC=C1'] + Cl3, '[Pd+2]', 'SP')
    core.AddConformer(randomSeed = 1)
    assert core.GetNumConformers() == 1
    X = ComplexFromLigands([f'C[P:1](C)[C{tag}-]1(->[Fe+2]<-[CH-]2C=CC=C2)C=CC=C1C'] + Cl3, '[Pd+2]', 'SP')
    assert X.AddConstrainedConformer(core, 0, maxAttempts = 10) == 0
    assert X.GetIUPACDescriptor(0)['verified']


def test_MirroredFileIsNotVerified(tmp_path):
    X = _Pd(_Josi('@', '@'))
    X.AddConformer(randomSeed = 1)
    assert X.GetNumConformers() == 1 and X.GetIUPACDescriptor(0)['verified']
    X.ToXYZ(str(tmp_path / 'a.xyz'))
    lines = open(tmp_path / 'a.xyz').read().split('\n')
    for i, line in enumerate(lines[2:], 2):
        f = line.split()
        if len(f) >= 4:
            f[1] = str(-float(f[1]))
            lines[i] = ' '.join(f)
    open(tmp_path / 'm.xyz', 'w').write('\n'.join(lines))
    assert not ComplexFromXYZFile(str(tmp_path / 'm.xyz')).GetIUPACDescriptor(0)['verified']
