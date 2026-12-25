'''Exchange of coordination states with the T-REX line notation

T-REX (Transition-metal Representation for EXchange) is described in

    A. Kevlishvili, D. Dorabawila, "Taming T-REX: a text representation for
    transition metal complexes", Digital Discovery, 2026, 5, 2845-2860,
    DOI: 10.1039/D6DD00129G

and implemented in the package https://github.com/KevlishviliGroup/trex
(MIT license). The package is an optional dependency: the strings are
built, canonicalized and parsed by it, and its own function computes the
chirality flag from the positions of the donor atoms. Nothing of EPiC-MACE
is added to the string.

A T-REX string is never taken as an identifier of a stereomer on trust.
The exported string is parsed back, the coordination states it stands for
are rebuilt as complexes and compared with the original one, see _Export.
'''

#%% Imports

import re
from itertools import product, permutations

from rdkit import Chem

from ._parameters import params
from ._smiles_parsing import _GenuineIsotope, _SetLabel, _SanitizeFlags, MolToSmiles

try:
    from trex.model import TrexFull, LigandPayload, MapSite
    from trex.canon_full import canonicalize_full, pretty_trex_full
    from trex.parse_full import parse_trex_full, canonicalize_trex_full_string
    from trex.chirality import compute_chirality
    _ImportError = None
except Exception as e: # the package or one of its dependencies is missing
    _ImportError = f'{type(e).__name__}: {e}'


#%% Constants

Reference = ('A. Kevlishvili, D. Dorabawila, Digital Discovery, 2026, 5, 2845-2860, '
             'DOI: 10.1039/D6DD00129G')
Repository = 'https://github.com/KevlishviliGroup/trex'
# the revision of the package the adapter was written for and tested with
TestedRevision = '66dc90d38406790df75b2a11d0d6ffb6ae5b5802'

# numbers of trans pairs and of single sites of the T-REX MAP block
_Shapes = {'OH': (3, 0), 'SP': (2, 0), 'SPY': (2, 1), 'TBP': (1, 3),
           'TET': (0, 4), 'SAN': (1, 0)}

# limits of the search over the equivalent numberings of the donor atoms
_MaxMatches = 5000
_MaxNumberings = 256

_ChiralTags = (Chem.ChiralType.CHI_TETRAHEDRAL_CW, Chem.ChiralType.CHI_TETRAHEDRAL_CCW)


class _NoExport(Exception):
    '''The complex is outside of the supported classes'''


#%% Package info

def _Available():
    '''True if the trex package can be used'''
    return _ImportError is None


def _InstalledRevision():
    '''Version of the installed trex package and, if it was installed from
    a git repository, the commit'''
    version, commit = None, None
    try:
        from importlib import metadata
        dist = metadata.distribution('trex-notation')
        version = dist.version
        text = dist.read_text('direct_url.json')
        if text:
            import json
            commit = json.loads(text).get('vcs_info', {}).get('commit_id')
    except Exception:
        pass

    return version, commit


#%% Geometry

def _TransPairs(geom):
    '''Pairs of trans positions and the remaining positions of a polyhedron'''
    G = params.Geoms[geom]
    nums = sorted(k for k in G if isinstance(k, int))
    pairs, used = [], set()
    for i in nums:
        for j in nums:
            if i >= j or i in used or j in used:
                continue
            a, b = G[i], G[j]
            dot = a.x*b.x + a.y*b.y + a.z*b.z
            if dot < -0.999 * (a.Length() * b.Length()):
                pairs.append((i, j))
                used.update((i, j))
    singles = [i for i in nums if i not in used]

    return pairs, singles


def _Coord(geom, num):
    p = params.Geoms[geom][num]
    return (float(p.x), float(p.y), float(p.z))


#%% Ligands

def _WrittenOrder(mol):
    '''Order in which RDKit writes the atoms of a parsed SMILES without
    canonicalization: the atom indexes of the T-REX MAP block count the
    atoms in this order (trex.smiles_map_utils, mode "smiles")'''
    m = Chem.RemoveHs(Chem.Mol(mol), sanitize = False)
    if m.GetNumAtoms() != mol.GetNumAtoms():
        raise _NoExport('ligand with explicit hydrogen atoms')
    for a in m.GetAtoms():
        a.SetAtomMapNum(a.GetIdx() + 1)
    smiles = Chem.MolToSmiles(m, canonical = False, ignoreAtomMapNumbers = False)
    order = [int(x) - 1 for x in re.findall(r':(\d+)\]', smiles)]
    if sorted(order) != list(range(m.GetNumAtoms())):
        raise _NoExport('order of the atoms of a ligand SMILES was not recovered')

    return order


def _FreeLigands(X):
    '''Cuts the complex into the free ligands

    Returns:
        Tuple[List[Tuple[str, List[dict], bool]], List[int]]: for each
            ligand its isomeric SMILES, the dictionaries position of the
            donor atom => 1-based number of the atom in the SMILES for all
            symmetry-equivalent ways to number the donor atoms, and True
            if all of them were found; indexes (in Complex.mol) of the
            atoms whose configuration is defined in the complex but cannot
            be written for the free ligand
    '''
    mol = Chem.RWMol(X.mol)
    idx_CA = X._idx_CA
    CA = mol.GetAtomWithIdx(idx_CA)
    for a in mol.GetAtoms():
        a.SetIntProp('_mace_idx', a.GetIdx())
    for donor in CA.GetNeighbors():
        if donor.GetAtomicNum() == 0:
            raise _NoExport('haptic ligands are not exported')
        pos = donor.GetAtomMapNum()
        if not pos:
            raise _NoExport('positions of the donor atoms are not set')
        mass = _GenuineIsotope(donor)
        donor.SetIntProp('_mace_pos', pos)
        # the chiral tag refers to the order of the bonds of the atom; the
        # bond to the central atom becomes the lone pair, which RDKit
        # places after the three remaining neighbours
        if donor.GetChiralTag() in _ChiralTags and donor.GetDegree() == 4:
            k = [b.GetOtherAtomIdx(donor.GetIdx()) for b in donor.GetBonds()].index(idx_CA)
            if (3 - k) % 2:
                donor.InvertChirality()
        donor.SetAtomMapNum(0)
        donor.SetIsotope(mass)
    tagged = {a.GetIdx() for a in mol.GetAtoms()
              if a.GetChiralTag() in _ChiralTags and a.GetIdx() != idx_CA}
    mol.RemoveAtom(idx_CA)
    mol = mol.GetMol()
    try:
        Chem.SanitizeMol(mol, _SanitizeFlags())
        Chem.AssignStereochemistry(mol, cleanIt = True, force = True)
    except (ValueError, RuntimeError) as e:
        raise _NoExport(f'free ligands were not sanitized: {e}')
    kept = {a.GetIntProp('_mace_idx') for a in mol.GetAtoms()
            if a.GetChiralTag() in _ChiralTags}
    lost = sorted(tagged - kept)
    ligands = []
    for frag in Chem.GetMolFrags(mol, asMols = True, sanitizeFrags = False):
        smiles = Chem.MolToSmiles(frag)
        m = Chem.MolFromSmiles(smiles)
        if m is None or m.GetNumAtoms() != frag.GetNumAtoms():
            raise _NoExport(f'SMILES of a free ligand was not read back: {smiles}')
        out = [int(i) for i in frag.GetProp('_smilesAtomOutputOrder').strip('[],').split(',')]
        new = {old: i for i, old in enumerate(out)} # atom of frag => atom of m
        written = _WrittenOrder(m)
        donors = {a.GetIntProp('_mace_pos'): new[a.GetIdx()]
                  for a in frag.GetAtoms() if a.HasProp('_mace_pos')}
        if not donors:
            raise _NoExport('a fragment is not bonded to the central atom')
        # the numbers of the donor atoms are defined up to the symmetry of
        # the ligand: all equivalent sets of numbers
        variants, seen = [], set()
        matches = m.GetSubstructMatches(m, uniquify = False, useChirality = True,
                                        maxMatches = _MaxMatches)
        identity = tuple(range(m.GetNumAtoms()))
        for match in [identity] + [x for x in matches if x != identity]:
            sites = {pos: written.index(match[idx]) + 1 for pos, idx in donors.items()}
            key = tuple(sorted(sites.items()))
            if key not in seen:
                seen.add(key)
                variants.append(sites)
        ligands.append((smiles, variants, len(matches) < _MaxMatches))

    return ligands, lost


#%% Export

def _Build(X, ligands):
    '''T-REX object of the complex, the ideal positions of the donor atoms
    are attached to the sites (they are not a part of the string)'''
    CA = X.mol.GetAtomWithIdx(X._idx_CA)
    site = {}
    for i, (smiles, sites) in enumerate(ligands):
        for pos, num in sites.items():
            site[pos] = MapSite(lig = i + 1, atoms = [num], coord = _Coord(X.geom, pos))
    pairs, singles = _TransPairs(X.geom)
    if sorted(site) != sorted([i for pair in pairs for i in pair] + singles):
        raise _NoExport('not all positions of the polyhedron are occupied')

    return TrexFull(metal = CA.GetSymbol(), ox = CA.GetFormalCharge(), spin = None,
                    ligands = [LigandPayload(kind = 'SMILES', text = smiles)
                               for smiles, _ in ligands],
                    pairs = [(site[i], site[j]) for i, j in pairs],
                    singles = [site[i] for i in singles],
                    G = 'O' if X.geom == 'OH' else None, X = None)


def _Placements(geom, T):
    '''The ways to put the sites of a parsed T-REX object on the positions
    of the polyhedron so that the trans pairs are trans: one for each of
    the two mirror images. All other ways are rotations of these two.

    Returns:
        List[dict]: (ligand, atoms) => position
    '''
    pairs, singles = _TransPairs(geom)
    key = lambda s: (s.lig, tuple(s.atoms))
    base = {}
    for (i, j), (a, b) in zip(pairs, T.pairs):
        base[key(a)], base[key(b)] = i, j
    for i, s in zip(singles, T.singles):
        base[key(s)] = i
    # mirror image: reflection that swaps two positions
    if pairs:
        i, j = pairs[0]
    else:
        i, j = singles[:2]
    swap = {i: j, j: i}
    mirror = {k: swap.get(v, v) for k, v in base.items()}

    return [base, mirror]


def _SetCoords(T, geom, placement):
    for s in [s for pair in T.pairs for s in pair] + list(T.singles):
        s.coord = _Coord(geom, placement[(s.lig, tuple(s.atoms))])


def _Rebuild(X, text):
    '''Rebuilds the coordination states a canonical T-REX string stands
    for: the sites are put on the polyhedron in the two mirror-image ways,
    and those ways are kept for which the trex package computes the
    chirality flag of the string. The meaning of the flag is thus taken
    from the package and not from a table.

    Returns:
        List[Complex]: different complexes described by the string
    '''
    from ._complex_init_mols import ComplexFromLigands
    T = parse_trex_full(text)
    shape = (len(T.pairs), len(T.singles))
    if shape != _Shapes[X.geom]:
        raise _NoExport('the string describes another polyhedron')
    mols = []
    for payload in T.ligands:
        m = Chem.MolFromSmiles(payload.text)
        if m is None:
            raise _NoExport(f'ligand of the string was not read: {payload.text}')
        mols.append((m, _WrittenOrder(m)))
    out = []
    for placement in _Placements(X.geom, T):
        _SetCoords(T, X.geom, placement)
        try:
            flag = compute_chirality(T)
        except Exception:
            flag = None
        if flag != T.X:
            continue
        ligands = []
        for n, (m, written) in enumerate(mols):
            m = Chem.Mol(m)
            for (lig, atoms), pos in placement.items():
                if lig == n + 1:
                    _SetLabel(m.GetAtomWithIdx(written[atoms[0] - 1]), pos)
            ligands.append(Chem.MolToSmiles(m, canonical = False))
        ox = T.ox
        CA = f'[{T.metal}{"+" if ox >= 0 else "-"}{abs(ox)}]' if ox else f'[{T.metal}]'
        Y = ComplexFromLigands(ligands, CA, X.geom, X.maxResonanceStructures)
        if not [1 for Z in out if Z.IsEqual(Y)]:
            out.append(Y)

    return out


def _WithoutCentres(X, idxs):
    '''Copy of the complex without the configuration of the given atoms'''
    mol = Chem.Mol(X.mol)
    for idx in idxs:
        mol.GetAtomWithIdx(idx).SetChiralTag(Chem.ChiralType.CHI_UNSPECIFIED)

    return X._NewLike(MolToSmiles(mol))


def _Numberings(ligands):
    '''Equivalent descriptions of the complex for the canonicalization:
    all orders of identical polydentate ligands and all equivalent sets of
    numbers of the donor atoms of each ligand

    Returns:
        Iterator[List[Tuple[str, dict]]]: SMILES and position => number
            of the donor atom, for each ligand
    '''
    ligands = sorted(ligands, key = lambda x: (x[0], sorted(x[1][0])))
    groups = {}
    for i, (smiles, variants, _) in enumerate(ligands):
        groups.setdefault(smiles if len(variants[0]) > 1 else (smiles, i), []).append(i)
    for perms in product(*[permutations(idxs) for idxs in groups.values()]):
        order = [i for perm in perms for i in perm]
        for sites in product(*[ligands[i][1] for i in order]):
            yield [(ligands[i][0], s) for i, s in zip(order, sites)]


def _Check(X, text, lost):
    '''Round trip of a canonical string

    Returns:
        Tuple[int, Optional[str]]: 0 and None if the string is canonical
            and describes this stereomer and no other; 1 and the reason
            if it does not define the stereomer completely; 2 and the
            reason if it describes something else
    '''
    reasons = []
    try:
        if canonicalize_trex_full_string(text) != text:
            reasons.append('canonicalization of the string is not idempotent')
        states = _Rebuild(X, text)
        ref = _WithoutCentres(X, lost) if lost else X
        if not states:
            return 2, 'no complex was rebuilt from the canonical string'
        if not [1 for Y in states if Y.IsEqual(ref)]:
            return 2, 'the canonical string describes another stereomer'
        if len(states) == 2 and states[0].IsEnantiomer(states[1]):
            reasons.append('the string has no chirality flag for this arrangement '
                           'and describes both enantiomers')
        elif len(states) > 1:
            reasons.append('the string describes more than one stereomer')
    except Exception as e:
        return 2, f'round trip failed: {type(e).__name__}: {e}'
    if reasons:
        return 1, '; '.join(reasons)

    return 0, None


def _Export(X):
    '''Exports a complex to T-REX and checks what the string keeps

    The string is "verified" if (1) the canonicalization of the canonical
    string returns it unchanged, and (2) the string, parsed back and
    rebuilt as complexes (central atom and its charge, ligands with their
    stereochemistry, donor atoms, trans relations, polyhedron, chirality
    flag), gives exactly one complex which is equal to the original one in
    the sense of Complex.IsEqual, i.e. under all rotations of the
    polyhedron and permutations of equivalent ligands. Otherwise the
    status is "partial" and the reason says what is lost, or, if the
    string stands for another stereomer, "unsupported" without a string.

    The numbers of the donor atoms of a symmetric ligand can be chosen in
    several equivalent ways, and the canonical string of the trex package
    can depend on this choice. All choices are canonicalized by the
    package, and the first string in the alphabetical order that passes
    the round trip is taken, so that the result does not depend on the
    way the complex was written.

    Returns:
        dict: "trex_string", "trex_status" (verified, partial, unsupported
            or unavailable), "trex_reason", "chirality_flag",
            "oxidation_state", "lost_centres" (atom indexes in Complex.mol)
    '''
    out = {'trex_string': None, 'trex_status': 'unavailable', 'trex_reason': None,
           'chirality_flag': None, 'oxidation_state': None, 'lost_centres': []}
    if not _Available():
        out['trex_reason'] = f'the trex package is not installed ({_ImportError})'
        return out
    out['trex_status'] = 'unsupported'
    try:
        if X.geom not in _Shapes:
            raise _NoExport(f'geometry {X.geom} is not exported')
        if X.err_init:
            raise _NoExport('positions of the donor atoms are not defined')
        ligands, lost = _FreeLigands(X)
        complete = all(full for _, _, full in ligands)
        found = {}
        for n, chosen in enumerate(_Numberings(ligands)):
            if n == _MaxNumberings:
                complete = False
                break
            T = canonicalize_full(_Build(X, chosen))
            try:
                T.X = compute_chirality(T)
            except Exception as e:
                raise _NoExport(f'chirality flag was not computed: {type(e).__name__}: {e}')
            found[pretty_trex_full(T)] = (T.X, T.ox)
    except _NoExport as e:
        out['trex_reason'] = str(e)
        return out
    except Exception as e:
        out['trex_reason'] = f'export failed: {type(e).__name__}: {e}'
        return out
    out['lost_centres'] = lost
    # the first string that keeps the most
    best = None
    for text in sorted(found):
        level, reason = _Check(X, text, lost)
        if best is None or level < best[0]:
            best = (level, reason, text)
        if level == 0:
            break
    level, reason, text = best
    if level == 2:
        # a string that stands for something else is not given out
        out['trex_reason'] = f'{reason} ({text})'
        return out
    reasons = []
    if lost:
        reasons.append('configuration of %s exists only in the complex and is not '
                       'written in the SMILES of the free ligand' %
                       ', '.join(f'<{X.mol.GetAtomWithIdx(i).GetSymbol()}{i}>' for i in lost))
    if reason:
        reasons.append(reason)
    if not complete:
        reasons.append('not all equivalent numberings of the donor atoms were tried, '
                       'the string can depend on the way the complex is written')
    out.update({'trex_string': text, 'chirality_flag': found[text][0],
                'oxidation_state': found[text][1],
                'trex_status': 'partial' if reasons else 'verified',
                'trex_reason': '; '.join(reasons) or None})

    return out
