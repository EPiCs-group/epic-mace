'''Exchange of structures with ChemDraft (https://github.com/jgassens/ChemDraft),
a chemical drawing program with a command-line interface.

- Import: a structure drawn in ChemDraft (or any other editor) and saved as
  MOL (V2000/V3000) or CDXML is read with RDKit and converted to the SMILES
  input of MACE (:func:`SmilesFromStructureFile`). ChemDraft is not needed
  for this.
- Export: 2D drawings (SVG) and editable files (CDXML, MOL) of stereomers
  are made by the ChemDraft command-line tool (:class:`ChemDraft`), which
  needs a ChemDraft checkout with Node and pnpm. The checkout is given by
  the argument or by the environment variable ``CHEMDRAFT_DIR``.

A 2D drawing shows the ligands with their own stereocentres; the
configuration of the metal centre (which donor is trans to which) is not
shown by a 2D drawing and is given by the IUPAC descriptor.
'''

#%% Imports

import json
import os
import shutil
import subprocess
import tempfile

from rdkit import Chem

from ._smiles_parsing import _AssignStereo, _GenuineIsotope, _WriteSmiles


#%% Import

def _SetDonorChirality(mol):
    '''Sets the chirality tags of the donor atoms from the wedged bonds of a
    MOL file (in place). RDKit does not count dative bonds as neighbours and
    drops the configuration of coordinated amines'''
    copy = Chem.RWMol(mol)
    wedged = False
    for bond in copy.GetBonds():
        if bond.GetBondType() == Chem.BondType.DATIVE:
            bond.SetBondType(Chem.BondType.SINGLE)
        # 1 is a solid wedge, 3 is a hashed one
        cfg = bond.GetPropsAsDict().get('_MolFileBondCfg')
        if cfg in (1, 3):
            bond.SetBondDir(Chem.BondDir.BEGINWEDGE if cfg == 1 else Chem.BondDir.BEGINDASH)
            wedged = True
    if not wedged:
        return
    copy.UpdatePropertyCache(strict = False)
    Chem.AssignChiralTypesFromBondDirs(copy)
    for bond in mol.GetBonds():
        if bond.GetBondType() == Chem.BondType.DATIVE:
            idx = bond.GetBeginAtomIdx()
            mol.GetAtomWithIdx(idx).SetChiralTag(copy.GetAtomWithIdx(idx).GetChiralTag())


def _ReadStructure(text, fmt):
    '''Reads one structure from the text of a MOL, CDXML or SMILES file'''
    fmt = fmt.lower().lstrip('.')
    if fmt in ('mol', 'sdf', 'mdl'):
        mol = Chem.MolFromMolBlock(text, sanitize = False, removeHs = False)
        mols = [mol] if mol is not None else []
    elif fmt == 'cdxml':
        if not hasattr(Chem, 'MolsFromCDXML'):
            raise ValueError('Reading CDXML needs RDKit 2023.03 or newer; '
                             'save the structure as MOL instead')
        mols = [m for m in Chem.MolsFromCDXML(text, sanitize = False, removeHs = False)
                if m is not None]
    elif fmt in ('smi', 'smiles', 'txt'):
        smiles = (text.split() or [''])[0]
        mol = Chem.MolFromSmiles(smiles, sanitize = False) if smiles else None
        mols = [mol] if mol is not None else []
    else:
        raise ValueError(f'Unknown structure format: {fmt} (use MOL, CDXML or SMILES)')
    if not mols:
        raise ValueError('No structure could be read from the file')
    if len(mols) > 1:
        raise ValueError(f'The file has {len(mols)} structures; save one complex per file')
    mol = mols[0]
    _SetDonorChirality(mol)
    mol.UpdatePropertyCache(strict = False)
    Chem.SanitizeMol(mol, Chem.SanitizeFlags.SANITIZE_ALL ^ Chem.SanitizeFlags.SANITIZE_PROPERTIES)
    _AssignStereo(mol)
    return mol


def _IsMetal(atom):
    '''Checks if the atom is a d- or f-element'''
    Z = atom.GetAtomicNum()
    return (21 <= Z <= 30 or 39 <= Z <= 48 or 57 <= Z <= 80 or 89 <= Z <= 112)


def SmilesFromStructureFile(text, fmt, labelDonors = True):
    '''Converts a drawn structure to the SMILES input of MACE

    Arguments:
        text (str): contents of a MOL, CDXML or SMILES file
        fmt (str): "mol", "cdxml" or "smiles"
        labelDonors (bool): if no atom has a map number, the atoms bonded
            to the metal by dative bonds get the label 1 (donor atoms)

    Returns:
        Tuple[str, List[str]]: SMILES and warnings (e.g. no dative bonds)
    '''
    mol = _ReadStructure(text, fmt)
    warnings = []
    metals = [a for a in mol.GetAtoms() if _IsMetal(a)]
    if len(metals) != 1:
        warnings.append(f'{len(metals)} metal atoms found; MACE expects one central atom')
    dative = [b for b in mol.GetBonds() if b.GetBondType() == Chem.BondType.DATIVE]
    if metals and not dative:
        warnings.append('No dative bonds: draw the bonds to the metal as coordination '
                        '(dative) bonds, donor atom -> metal, or edit the SMILES')
    if labelDonors and not any(a.GetAtomMapNum() for a in mol.GetAtoms()):
        for b in dative:
            for a in (b.GetBeginAtom(), b.GetEndAtom()):
                if not _IsMetal(a):
                    a.SetAtomMapNum(1)
    for a in mol.GetAtoms():
        a.SetNoImplicit(a.GetNumExplicitHs() > 0 or a.GetNoImplicit())
    return _WriteSmiles(mol), warnings


#%% Export

def DepictionSmiles(X):
    '''SMILES of a complex for drawing: without the donor labels of MACE
    (map numbers and the isotope field that stores them); genuine isotopes,
    charges and the stereocentres of the ligands are kept; the
    configuration of the central atom cannot be drawn in 2D and is dropped'''
    mol = Chem.Mol(X.mol)
    for a in mol.GetAtoms():
        a.SetIsotope(_GenuineIsotope(a))
        a.SetAtomMapNum(0)
        if _IsMetal(a):
            a.SetChiralTag(Chem.ChiralType.CHI_UNSPECIFIED)
    # the writer of MACE: RDKit writes wrong parities for atoms with a
    # dative bond (coordinated amines, etc.)
    return _WriteSmiles(mol)


class ChemDraftError(Exception):
    '''The ChemDraft command-line tool is not available or failed'''


def FindChemDraft(path = None):
    '''Directory of a ChemDraft checkout (argument or CHEMDRAFT_DIR); None
    if not found or pnpm is not installed'''
    path = path or os.environ.get('CHEMDRAFT_DIR')
    if not path or not shutil.which('pnpm'):
        return None
    path = os.path.abspath(os.path.expanduser(path))
    if not os.path.isfile(os.path.join(path, 'packages', 'chemdraft-cli', 'src', 'cli.ts')):
        return None
    return path


class ChemDraft:
    '''The ChemDraft command-line tool of a checkout

    Arguments:
        path (Optional[str]): ChemDraft checkout; CHEMDRAFT_DIR by default
        timeout (float): seconds per call
    '''

    def __init__(self, path = None, timeout = 120):
        self.path = FindChemDraft(path)
        if self.path is None:
            raise ChemDraftError('ChemDraft not found: set CHEMDRAFT_DIR to a ChemDraft '
                                 'checkout (github.com/jgassens/ChemDraft, after '
                                 '"pnpm install") and install pnpm')
        self.timeout = timeout

    def Run(self, subcommand, args):
        '''Runs a subcommand; returns the JSON results (one per job)'''
        # "-s" keeps the pnpm banner out of the JSON lines; the shell
        # emulator keeps backslashes of SMILES unchanged on Windows
        cmd = [shutil.which('pnpm'), '-s', '--config.shell-emulator=true',
               '--dir', self.path, 'chemdraft', subcommand] + list(args)
        try:
            proc = subprocess.run(cmd, capture_output = True, text = True,
                                  timeout = self.timeout)
        except subprocess.TimeoutExpired:
            raise ChemDraftError(f'ChemDraft {subcommand} did not finish in {self.timeout} s')
        results = []
        for line in proc.stdout.splitlines():
            line = line.strip()
            if line.startswith('{'):
                try:
                    results.append(json.loads(line))
                except json.JSONDecodeError:
                    pass
        if not results:
            msg = (proc.stderr or proc.stdout).strip().splitlines()[-5:]
            raise ChemDraftError(f'ChemDraft {subcommand} failed (exit code '
                                 f'{proc.returncode}): ' + ' '.join(msg))
        bad = [r for r in results if not r.get('ok')]
        if bad:
            raise ChemDraftError(f'ChemDraft {subcommand}: ' +
                                 '; '.join(str(r.get('error') or r) for r in bad))
        return results

    def Render(self, smiles, path, style = 'document'):
        '''Draws a structure; path ends in .svg or .png. Returns the result
        of ChemDraft (with "warnings")'''
        args = ['--smiles', smiles, '--out', path]
        if style:
            args += ['--style', style]
        return self.Run('render', args)[0]

    def Export(self, smiles, path):
        '''Writes an editable file; the format follows the extension of path
        (.cdxml, .mol, .sdf, .smi). Returns the result of ChemDraft'''
        return self.Run('export', ['--smiles', smiles, '--out', path])[0]

    def DrawComplex(self, X):
        '''SVG text of the 2D drawing of a complex and the warnings'''
        with tempfile.TemporaryDirectory() as tmp:
            path = os.path.join(tmp, 'complex.svg')
            res = self.Render(DepictionSmiles(X), path)
            with open(path, encoding = 'utf-8') as inpf:
                return inpf.read(), res.get('warnings') or []

    def ExportComplex(self, X, fmt = 'cdxml'):
        '''Contents of a CDXML or MOL file of a complex and the warnings'''
        with tempfile.TemporaryDirectory() as tmp:
            path = os.path.join(tmp, f'complex.{fmt}')
            res = self.Export(DepictionSmiles(X), path)
            with open(path, encoding = 'utf-8') as inpf:
                return inpf.read(), res.get('warnings') or []
