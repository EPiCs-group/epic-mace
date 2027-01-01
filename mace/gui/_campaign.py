'''Contents of a campaign database in the form that the page of the campaign
explorer needs. Nothing is written to the database.'''

#%% Imports

import math
import os
from collections import OrderedDict
from threading import Lock

import numpy as np

from .. import _compare, _db, _orientation, _schematic, _uma


#%% Constants

MaxStructures = 4           # in one comparison
CacheSize = 256             # restored structures
UFF = 'UFF'


#%% Helpers

class RequestError(ValueError):
    '''The request cannot be fulfilled; the text is for the user'''


def _Level(row):
    '''Key and label of the level of theory of a row, or None if the row has
    no result'''
    if row.kind == 'conformer':
        return UFF, 'UFF, generated structures'
    if row.kind == 'optimized' and row.status == 'done':
        state = f'charge {row.total_charge}, multiplicity {row.multiplicity}'
        return (f'{row.model}|{row.task}|{row.total_charge}|{row.multiplicity}',
                f'{row.model}, {state}')
    return None


def _Energy(row):
    '''Energy in kcal/mol'''
    return row.E_UFF if row.kind == 'conformer' else row.energy*_uma.EV_TO_KCAL


def _Flags(row):
    '''Reasons to look at a structure before its energy is used'''
    flags = []
    if row.kind == 'optimized':
        n = row.get('n_lost_donors', 0)
        if n:
            flags.append(f'{n} donor atom{"s" if n > 1 else ""} lost')
        check = row.get('shape_check')
        if check in ('changed', 'boundary', 'irregular'):
            text = {'changed': 'coordination shape changed', 'boundary': 'between two shapes',
                    'irregular': 'irregular coordination shape'}[check]
            start, end = row.get('shape_start'), row.get('shape')
            flags.append(f'{text} ({start} \u2192 {end})' if start != end else text)
        if not row.get('converged', True):
            flags.append('optimization not converged')
    if row.get('iupac_verified') is not None and not row.iupac_verified:
        flags.append('configuration differs from the descriptor')
    return flags


def _Clean(value):
    '''Values that JSON knows'''
    if isinstance(value, dict):
        return {str(key): _Clean(val) for key, val in value.items()}
    if isinstance(value, (list, tuple)):
        return [_Clean(val) for val in value]
    if isinstance(value, np.generic):
        value = value.item()
    if isinstance(value, float):
        return round(value, 5) if math.isfinite(value) else None
    return value


#%% Campaign

class Campaign:
    '''Read-only view of a database

    Arguments:
        path (str): path of the database
    '''

    def __init__(self, path):
        _db.CheckPath(path, exists = True)
        self.path = os.path.abspath(path)
        self._lock = Lock()
        self._structures = OrderedDict()
        self._drawings = {}
        self._overview = (None, None)

    def Version(self):
        '''Changes when something is written to the file'''
        stat = os.stat(self.path)
        return f'{stat.st_mtime_ns}-{stat.st_size}'

    def _Rows(self, **keys):
        return _db.Connect(self.path).select(include_data = False, **keys)

    def Overview(self):
        '''Complexes in the database'''
        version = self.Version()
        if self._overview[0] == version:
            return self._overview[1]
        systems = OrderedDict()
        for row in self._Rows():
            if row.get('kind') not in ('conformer', 'no_conformers', 'optimized'):
                continue
            item = systems.setdefault(row.name, {'name': row.name, 'formula': '', 'isomers': set(),
                                                 'conformers': 0, 'optimized': 0})
            item['isomers'].add(row.iso)
            if row.kind != 'no_conformers':
                item['formula'] = row.formula
            item['conformers'] += row.kind == 'conformer'
            item['optimized'] += row.kind == 'optimized' and row.status == 'done'
        for item in systems.values():
            item['isomers'] = len(item['isomers'])
        res = _Clean({'file': os.path.basename(self.path), 'version': version,
                      'max_structures': MaxStructures, 'systems': list(systems.values())})
        self._overview = (version, res)
        return res

    def System(self, name):
        '''Stereomers of a complex, their drawings, and the energies of all
        structures at each level of theory'''
        version = self.Version()
        isomers, levels = {}, OrderedDict()
        status = {'failed': 0, 'running': 0, 'interrupted': 0}
        charge, multiplicity, formula = set(), set(), ''
        for row in self._Rows(name = name):
            if row.get('kind') not in ('conformer', 'no_conformers', 'optimized'):
                continue
            isomer = isomers.setdefault(row.iso, {
                'iso': row.iso, 'failure': None, 'first': None,
                **{key: row.get(key) for key in ('geom', 'iupac', 'skew_line', 'ligand_stereo',
                                                 'trex', 'family_code', 'chiral')}})
            if row.kind == 'no_conformers':
                isomer['failure'] = row.failure
                continue
            formula = row.formula
            if row.kind == 'conformer':
                charge.add(row.total_charge)
                multiplicity.add(row.multiplicity)
                if isomer['first'] is None:
                    isomer['first'] = row.id
            level = _Level(row)
            if level is None:
                status[row.status] = status.get(row.status, 0) + 1
                continue
            entries = levels.setdefault(level[0], {'key': level[0], 'label': level[1],
                                                   'entries': []})['entries']
            entries.append({'id': row.id, 'iso': row.iso, 'conf': row.conf, 'E': _Energy(row),
                            'start_id': row.get('start_id'), 'source': row.get('source'),
                            'left_out': row.get('left_out'), 'flags': _Flags(row),
                            'shape': row.get('shape'), 'rmsd': row.get('rmsd')})
        if not isomers:
            raise RequestError(f'There is no complex {name} in the database')
        for level in levels.values():
            best = min(item['E'] for item in level['entries'])
            for item in level['entries']:
                item['dE'] = item.pop('E') - best
        for isomer in isomers.values():
            isomer['svg'], isomer['orientation'] = self._Drawing(name, isomer.pop('first'))
        return _Clean({'name': name, 'version': version, 'formula': formula,
                       'charge': sorted(charge), 'multiplicity': sorted(multiplicity),
                       'isomers': [isomers[iso] for iso in sorted(isomers)],
                       'levels': list(levels.values()), 'status': status})

    def _Drawing(self, name, idx):
        '''Drawing of a stereomer and the label of :mod:`mace._orientation`'''
        if idx is None:
            return None, None
        if (name, idx) not in self._drawings:
            svg = label = None
            try:
                row = _db.Connect(self.path).get(id = idx)
                X = _db.ComplexFromRow(row)
                svg = _schematic.Schematic(X)
                label = _orientation.OrientationLabel(X, int(row.conf))
            except Exception:
                # a picture is not worth an error
                pass
            self._drawings[name, idx] = svg, label
        return self._drawings[name, idx]

    def _Orientation(self, row, X):
        '''Label of a structure: that of its stereomer, if the optimization
        did not turn the group over'''
        try:
            label = _orientation.OrientationLabel(X, int(row.conf))
        except Exception:
            return None
        first = next(self._Rows(kind = 'conformer', name = row.name, iso = row.iso, limit = 1), None)
        known = self._Drawing(row.name, first.id)[1] if first else None
        return known if _orientation.SameSide(label, known) else label

    def _Structure(self, idx):
        '''Row and structure; the last ones are kept in memory'''
        try:
            row = _db.Connect(self.path).get(id = idx)
        except KeyError:
            raise RequestError(f'Structure {idx} is not in the database')
        if _Level(row) is None:
            raise RequestError(f'Structure {idx} has no result')
        key = (idx, row.mtime)
        with self._lock:
            if key in self._structures:
                self._structures.move_to_end(key)
                return row, self._structures[key]
        X = _db.ComplexFromRow(row)
        structure = _compare.Structure(X, int(row.conf))
        structure.orientation = self._Orientation(row, X)
        with self._lock:
            self._structures[key] = structure
            while len(self._structures) > CacheSize:
                self._structures.popitem(last = False)
        return row, structure

    @staticmethod
    def _SelectedAtoms(structures, atoms, mirror):
        '''Three atoms of each structure to align on

        Arguments:
            structures (Dict[int, Structure]): the reference first
            atoms (Dict[int, List[int]]): selected atoms of some structures.
                In the others, the partners of the atoms of the first
                structure with a selection are taken

        Returns:
            Tuple[Dict[int, List[int]], Dict[int, str]]: the atoms, and the
            reasons for the structures without them
        '''
        found, errors = {}, {}
        source = next((idx for idx in structures if idx in atoms), None)
        if source is None:
            raise RequestError('Select three atoms of one of the structures')
        for idx, S in structures.items():
            try:
                found[idx] = list(atoms[idx]) if idx in atoms else \
                             _compare.FindAtoms(structures[source], S, atoms[source], mirror)
                _compare.CheckAtoms(S, found[idx])
            except ValueError as e:
                found.pop(idx, None)
                errors[idx] = str(e)
        return found, errors

    def Compare(self, ids, fit = 'molecule', mirror = False, frame = None, atoms = None):
        '''Superimposes structures on the first one

        Arguments:
            ids (List[int]): rows of the database, the reference first
            fit, mirror: how to place the structures, see
                :func:`mace._compare.Superpose`. The numbers do not depend on
                fit: each RMSD is the lowest one for its atoms.
            frame (Optional[int]): row of the structure that defines the
                orientation of the picture, so that it does not turn over
                when another reference is chosen; by default, the reference
            atoms (Optional[Dict[int, List[int]]]): for the fit "atoms":
                three atoms (from 0) of at least one structure, see
                :meth:`_SelectedAtoms`. Structures without such atoms are
                placed as with the fit "part"

        Returns:
            dict: "structures" with coordinates in a common frame, and the
            tables "distances" and "angles"
        '''
        if not 0 < len(ids) <= MaxStructures or len(set(ids)) != len(ids):
            raise RequestError(f'From 1 to {MaxStructures} different structures can be compared')
        items = [self._Structure(idx) for idx in ids]
        row_A, A = items[0]
        selected, errors = {}, {}
        if fit == 'atoms':
            selected, errors = self._SelectedAtoms({row.id: S for row, S in items}, atoms or {}, mirror)
            fit = 'part'
        view, center = _compare.FirstView(A), A.coords[A.metal]
        if frame is not None and frame != ids[0]:
            try:
                F = self._Structure(frame)[1]
                if frame in selected and ids[0] in selected:
                    R, t = _compare.SuperposeAtoms(F, A, selected[frame], selected[ids[0]])[:2]
                else:
                    placed = _compare.Superpose(F, A, fit)
                    R, t = placed.R, placed.t
                # x @ R.T + t in the frame of F, then from its metal and turned
                view = _compare.FirstView(F) @ R
                center = (F.coords[F.metal] - t) @ R
            except ValueError:
                pass
        out, others = [], []
        for row, S in items:
            level = _Level(row)
            item = {'id': row.id, 'name': row.name, 'iso': row.iso, 'conf': row.conf,
                    'start_id': row.get('start_id'), 'source': row.get('source'), 'level': level[1], 'formula': row.formula,
                    'charge': row.total_charge, 'multiplicity': row.multiplicity,
                    'iupac': row.get('iupac'), 'skew_line': row.get('skew_line'),
                    'ligand_stereo': row.get('ligand_stereo'), 'orientation': S.orientation,
                    'trex': row.get('trex'),
                    'family_code': row.get('family_code'), 'geom': row.geom,
                    'flags': _Flags(row), 'moved': row.get('rmsd'),
                    'shape': (S.shape or {}).get('shape'), 'cshm': (S.shape or {}).get('cshm')}
            item.update(self._RelativeEnergy(row_A, row))
            item['selected'], item['selected_error'] = selected.get(row.id), errors.get(row.id)
            fitted = by_atoms = None
            if S is not A and row_A.id in selected and row.id in selected:
                by_atoms = _compare.SuperposeAtoms(A, S, selected[row_A.id], selected[row.id], mirror)
                item['selected_rmsd'] = by_atoms[2]
            if S is A:
                coords = (A.coords - center) @ view.T
            else:
                try:
                    fits = {key: _compare.Superpose(A, S, key, mirror)
                            for key in dict.fromkeys(('molecule', 'sphere', fit))}
                    fitted, placed = fits['molecule'], by_atoms[3] if by_atoms else fits[fit]
                    coords = (S.coords @ placed.R.T + placed.t - center) @ view.T
                    atom, shift = fitted.largest
                    item['fit'] = {'rmsd': fitted.rmsd, 'what': fitted.what,
                                   'rmsd_sphere': fits['sphere'].rmsd_sphere,
                                   'largest': shift, 'atom': A.Label(atom),
                                   'mirrored': fitted.mirrored, 'placed_mirrored': placed.mirrored,
                                   'n': len(fitted.pairs), 'n_matched': len(placed.matched)}
                except ValueError as e:
                    item['error'] = str(e)
                    item['placed'] = by_atoms is not None
                    coords = (S.coords - S.coords[S.metal]) @ _compare.FirstView(S).T if by_atoms is None else \
                             (S.coords @ by_atoms[0].T + by_atoms[1] - center) @ view.T
                others.append((S, fitted))
            item['atoms'] = [[symbol, *xyz] for symbol, xyz in zip(S.symbols, coords.tolist())]
            item['bonds'] = S.bonds
            item['metal'], item['donors'] = S.metal, S.donors
            item['labels'] = [S.Label(d) for d in S.donors]
            shown = set(S.nodes)
            # hydrogens on carbon are hidden at first, all others matter
            near = {i: [] for i in range(len(S.symbols))}
            for i, j in S.bonds:
                near[i].append(j)
                near[j].append(i)
            item['minor'] = [i for i, symbol in enumerate(S.symbols) if symbol == 'H' and
                             i not in shown and all(S.symbols[j] == 'C' for j in near[i])]
            out.append(item)
        distances, angles = _compare.CompareSpheres(A, others)

        return _Clean({'structures': out, 'distances': distances, 'angles': angles})

    @staticmethod
    def _RelativeEnergy(ref, row):
        '''Energy relative to the reference, or the reason why there is none'''
        if row.id == ref.id:
            return {'dE': 0.0}
        level, level_ref = _Level(row)[0], _Level(ref)[0]
        reason = None
        if (level == UFF) != (level_ref == UFF) or level.split('|')[:2] != level_ref.split('|')[:2]:
            reason = 'different methods'
        elif row.formula != ref.formula:
            reason = 'different composition'
        elif row.total_charge != ref.total_charge:
            reason = 'different charge'
        elif level == UFF and row.name != ref.name:
            reason = 'different complexes'
        if reason:
            return {'dE': None, 'dE_reason': reason}
        return {'dE': _Energy(row) - _Energy(ref)}
