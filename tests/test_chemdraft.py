'''Tests of the exchange with ChemDraft (mace/_chemdraft.py): import of
drawn structures (RDKit only) and the bridge to the ChemDraft
command-line tool, with a stand-in "pnpm" script instead of ChemDraft.'''

import os
import stat
import sys

import pytest
from rdkit import Chem
from rdkit.Chem import AllChem

import mace
from mace import _chemdraft as cd

SNS = ['C[S:1]CC[NH:1]CC[S:1]C', '[Cl-:1]', '[Cl-:1]', '[C-:1]#[O+]']

CDXML = '''<?xml version="1.0" encoding="UTF-8"?>
<CDXML><page id="p1"><fragment id="f1">
<n id="1" p="75 75" Element="78" Charge="2"/>
<n id="2" p="111 75" Element="7" NumHydrogens="3"/>
<n id="3" p="39 75" Element="7" NumHydrogens="3"/>
<n id="4" p="75 39" Element="17" Charge="-1"/>
<n id="5" p="75 111" Element="17" Charge="-1"/>
<b id="6" B="2" E="1" Order="dative"/>
<b id="7" B="3" E="1" Order="dative"/>
<b id="8" B="4" E="1" Order="dative"/>
<b id="9" B="5" E="1" Order="dative"/>
</fragment></page></CDXML>'''


def molblock(X, v3000):
    m = Chem.MolFromSmiles(cd.DepictionSmiles(X), sanitize = False)
    m.UpdatePropertyCache(strict = False)
    AllChem.Compute2DCoords(m)
    return Chem.MolToMolBlock(m, forceV3000 = v3000)


@pytest.mark.parametrize('v3000', [False, True])
@pytest.mark.parametrize('ligands, CA, geom, n', [
    (['[NH2:1]CC[NH2:1]'] * 2 + ['[Cl-:1]'] * 2, '[Co+3]', 'OH', 2),
    (SNS, '[Ru+2]', 'OH', 4),
    (['[*:1][C-]1C=CC=C1'] * 2, '[Fe+2]', 'SAN', 1),
])
def test_molfile_import(ligands, CA, geom, n, v3000):
    X = mace.ComplexFromLigands(ligands, CA, geom)
    smiles, warnings = cd.SmilesFromStructureFile(molblock(X, v3000), 'mol')
    assert warnings == []
    Y = mace.ComplexFromMol(mace.MolFromSmiles(smiles), geom)
    assert len(Y.GetStereomers('CA')) == n


@pytest.mark.parametrize('donor', [
    '[N@@H:4](C)CC', '[N@H:4](C)CC', '[N@:4](C)(CC)c1ccccc1', '[P@:4](C)(CC)c1ccccc1',
    '[S@:4](C)CC', '[NH2:4][C@H](C)CC', '[NH2:4]/C=C/C', '[NH2:4]/C=C\\C',
])
def test_molfile_keeps_stereo_of_ligands(donor):
    smiles = '[Cl-:1]->[Pd+2](<-[Cl-:2])(<-[NH3:3])<-' + donor
    X = mace.Complex(smiles, 'SP')
    m = Chem.Mol(X.mol)
    for atom in m.GetAtoms():
        atom.SetIsotope(0)
    N = m.GetNumAtoms()
    for shift in range(N):
        drawing = Chem.RenumberAtoms(m, [(i + shift) % N for i in range(N)])
        AllChem.Compute2DCoords(drawing)
        text = Chem.MolToMolBlock(drawing, forceV3000 = True)
        found, _ = cd.SmilesFromStructureFile(text, 'mol')
        assert X.IsEqual(mace.Complex(found, 'SP')), found


def test_cdxml_import():
    if not hasattr(Chem, 'MolsFromCDXML'):
        with pytest.raises(ValueError, match = 'CDXML'):
            cd.SmilesFromStructureFile(CDXML, 'cdxml')
        return
    smiles, warnings = cd.SmilesFromStructureFile(CDXML, 'cdxml')
    assert warnings == []
    X = mace.ComplexFromMol(mace.MolFromSmiles(smiles), 'SP')
    assert len(X.GetStereomers('CA')) == 2   # cis and trans


def test_import_warnings_and_errors():
    smiles, warnings = cd.SmilesFromStructureFile('Cl[Pt](Cl)(N)N', 'smiles')
    assert any('dative' in w for w in warnings)
    _, warnings = cd.SmilesFromStructureFile('CCO', 'smi')
    assert any('0 metal' in w for w in warnings)
    with pytest.raises(ValueError, match = 'format'):
        cd.SmilesFromStructureFile('x', 'png')
    with pytest.raises(ValueError, match = 'No structure'):
        cd.SmilesFromStructureFile('not a molfile', 'mol')
    with pytest.raises(ValueError, match = 'No structure'):
        cd.SmilesFromStructureFile('', 'smi')
    # existing labels are kept
    smiles, _ = cd.SmilesFromStructureFile('[NH3:2]->[Pt+2](<-[NH3:1])(<-[Cl-:3])<-[Cl-:4]', 'smi')
    assert ':1]' in smiles and ':4]' in smiles


def test_depiction_smiles():
    X = mace.ComplexFromLigands(SNS, '[Ru+2]', 'OH')
    Xs = X.GetStereomers('all')
    smis = {cd.DepictionSmiles(Y) for Y in Xs}
    for smi in smis:
        assert ':' not in smi and '[1' not in smi and '@' in smi   # N-H configuration
        assert '[Ru+2]' in smi                                    # no metal configuration
    # the two sides of N-H and of both S-Me, mirror images left out; the metal arrangement is not drawn
    assert len(smis) == 4


#%% Bridge to the command-line tool

FAKE_PNPM = r'''#!{python}
import json, sys
args = sys.argv[1:]
assert args[:2] == ['-s', '--config.shell-emulator=true'] and args[4] == 'chemdraft', args
sub, rest = args[5], args[6:]
opts = dict(zip(rest[::2], rest[1::2]))
if 'C1CC' in opts.get('--smiles', ''):
    print(json.dumps({{'ok': False, 'smiles': opts['--smiles'], 'error': 'bad SMILES'}}))
    sys.exit(1)
with open(opts['--out'], 'w') as f:
    f.write('<svg>' + sub + ' ' + opts.get('--style', '') + '</svg>' if opts['--out'].endswith('.svg')
            else '<CDXML/>')
print('progress', file=sys.stderr)
print(json.dumps({{'ok': True, 'smiles': opts['--smiles'], 'out': opts['--out'], 'warnings': ['w1']}}))
'''


@pytest.fixture
def fake_chemdraft(tmp_path, monkeypatch):
    if sys.platform.startswith('win'):
        pytest.skip('stand-in script needs a POSIX shell')
    bindir = tmp_path / 'bin'
    bindir.mkdir()
    pnpm = bindir / 'pnpm'
    pnpm.write_text(FAKE_PNPM.format(python = sys.executable))
    pnpm.chmod(pnpm.stat().st_mode | stat.S_IEXEC)
    checkout = tmp_path / 'ChemDraft'
    (checkout / 'packages' / 'chemdraft-cli' / 'src').mkdir(parents = True)
    (checkout / 'packages' / 'chemdraft-cli' / 'src' / 'cli.ts').write_text('')
    monkeypatch.setenv('PATH', str(bindir) + os.pathsep + os.environ['PATH'])
    monkeypatch.setenv('CHEMDRAFT_DIR', str(checkout))
    return checkout


def test_chemdraft_bridge(fake_chemdraft, tmp_path):
    tool = cd.ChemDraft()
    assert tool.path == str(fake_chemdraft)
    X = mace.ComplexFromLigands(['[NH2:1]CC[NH2:1]'] * 2 + ['[Cl-:1]'] * 2, '[Co+3]', 'OH')
    Y = X.GetStereomers('CA')[0]
    svg, warnings = tool.DrawComplex(Y)
    assert svg == '<svg>render document</svg>' and warnings == ['w1']
    cdxml, _ = tool.ExportComplex(Y, 'cdxml')
    assert cdxml == '<CDXML/>'
    with pytest.raises(cd.ChemDraftError, match = 'bad SMILES'):
        tool.Render('C1CC', str(tmp_path / 'x.svg'))


def test_chemdraft_missing(tmp_path, monkeypatch):
    monkeypatch.setenv('CHEMDRAFT_DIR', str(tmp_path))
    assert cd.FindChemDraft() is None
    with pytest.raises(cd.ChemDraftError, match = 'CHEMDRAFT_DIR'):
        cd.ChemDraft()
