'''Tests of the labels for donor atoms without a CIP descriptor (mace/_orientation.py)'''

import numpy as np
import pytest

import mace
from mace import _orientation

PNP = 'C[P:1](C)CC[N{}:1]{}CC[P:1](C)C'


def label(ligand, code):
    '''Label of a stereomer of Ru(PNP)(CO)(Cl)H'''
    X = mace.ComplexFromLigands([ligand, '[C-:1]#[O+]', '[Cl-:1]', '[H-:1]'], '[Ru+2]', 'OH')
    X = next(Y for Y in X.GetStereomers(regime = 'all', dropEnantiomers = True)
             if Y.GetStereoInfo()['family_code'] == code)
    # one embedding can fail with RDKit 2020.09
    for _ in range(5):
        X.AddConformers(1)
        if X.GetNumConformers():
            break
    return X, _orientation.OrientationLabel(X, 0)


@pytest.mark.parametrize('ligand, group', [(PNP.format('H', ''), 'NH'), (PNP.format('', '(C)'), 'NMe'),
                                           (PNP.format('', '(CC)'), 'NR')])
def test_two_sides(ligand, group):
    labels, texts = set(), set()
    for sign in '+-':
        X, text = label(ligand, f'OH:162435|4{sign}')
        labels.add(text)
        texts.add(X.GetIUPACDescriptor()['descriptor'])
    assert labels == {f'{group} syn to H', f'{group} syn to Cl'} and texts == {'OC-6-52'}


def test_label_follows_the_structure():
    '''It is read from the coordinates, not from the family code'''
    X, text = label(PNP.format('H', ''), 'OH:162435|4+')
    N = next(i for i in X._DAs if X.mol3D.GetAtomWithIdx(i).GetSymbol() == 'N')
    H = next(a.GetIdx() for a in X.mol3D.GetAtomWithIdx(N).GetNeighbors() if a.GetSymbol() == 'H')
    conf = X.mol3Dx.GetConformer(0)
    pos = lambda i: np.array(list(conf.GetAtomPosition(i)))
    axis = pos(X._idx_CA) - pos(N)
    axis /= np.linalg.norm(axis)
    vec = pos(H) - pos(N)
    conf.SetAtomPosition(H, (pos(N) + 2*vec.dot(axis)*axis - vec).tolist())
    assert {text, _orientation.OrientationLabel(X, 0)} == {'NH syn to H', 'NH syn to Cl'}


def test_groups_on_sulfur():
    '''The labels tell apart the stereomers with equal IUPAC descriptors'''
    X = mace.ComplexFromLigands(['CC[S:1]CC[NH:1]CC[S:1]CC', '[C-:1]#[O+]', '[Cl-:1]', '[H-:1]'], '[Ru+2]', 'OH')
    Xs = [Y for Y in X.GetStereomers('all') if Y.GetFamilyCode().startswith('OH:162435')]
    assert len(Xs) == 6
    labels = set()
    for Y in Xs:
        Y.AddConformers(1)
        text = _orientation.OrientationLabel(Y, 0)
        unresolved = Y.GetIUPACDescriptor()['status'] == 'unresolved'
        assert text.startswith('trans ') == unresolved
        assert text.count('SR syn to') == (1 if '\u00d7' in text else 2) and 'NH syn to' in text
        labels.add(text)
    assert len(labels) == 6


def test_no_label():
    X = mace.ComplexFromLigands(['[NH2:1]CC[NH2:1]']*2 + ['[Cl-:1]']*2, '[Co+3]', 'OH')
    X = X.GetStereomers(regime = 'all', dropEnantiomers = True)[0]
    X.AddConformers(1)
    assert _orientation.OrientationLabel(X, 0) is None


def test_same_side():
    same = _orientation.SameSide
    assert same(None, None) and same('NH syn to CO', 'NH syn to CO/Cl')
    assert not same('NH syn to H', 'NH syn to Cl') and not same(None, 'NH syn to Cl')
    assert not same('NH syn to H', 'PH syn to H') and not same('NH syn to H', '2\u00d7 NH syn to H')
    assert same('2\u00d7 SR syn to H', 'SR syn to H, SR syn to CO/H') and same('SR syn to H, SR syn to Cl', 'SR syn to Cl, SR syn to H')
    assert not same('2\u00d7 SR syn to H', 'SR syn to H, SR syn to Cl')
    assert not same('trans S\u2013S, NH syn to H', 'trans N\u2013S, NH syn to H')
