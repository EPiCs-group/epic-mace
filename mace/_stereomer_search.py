'''Exhaustive stereomer search with 3D feasibility check'''

#%% Imports

import time

import numpy as np
from rdkit import DistanceGeometry as DG


#%% Search results

class StereomerSearch():
    '''Results of an exhaustive stereomer search: every stereomer of a
    complex with the outcome of its 3D generation. Created by
    :meth:`mace.Complex.FindStereomers`.

    Attributes:
        records (List[dict]): one record per stereomer:

          - "complex" (Complex): the stereomer, with its conformers;
          - "rule_flags" (tuple): empirical rules that it breaks
            ("trans-cycle", "mer-rule");
          - "n_confs" (int): number of generated conformers;
          - "E_min" (Optional[float]): lowest force-field energy, kcal/mol;
          - "E_rel" (Optional[float]): E_min relative to the lowest E_min
            of all stereomers;
          - "failure" (Optional[str]): why 3D generation failed, or None;
          - "bounds_ok" (Optional[bool]): False if the distance bounds of the
            stereomer contradict each other (triangle inequality). Such a
            stereomer can be built only with distortions, and most cannot be
            built at all; it gets maxAttemptsContradict attempts;
          - "retried" (bool): True if the stereomer breaks no rule, got no
            3D within the iteration limit of the search and was tried again
            without the limit;
          - "time" (float): time of 3D generation, s;
          - "family_code", "equivalent_codes", "mirror_code", "chiral",
            "mirror_dropped": the description of the stereomer, see
            :meth:`mace.Complex.GetStereoInfo`. The stereomers are sorted by
            the family code (as generated if the numbering of the complex
            is "legacy"). The record of a chiral stereomer whose mirror
            image was dropped keeps the code of that image in "mirror_code";
          - "iupac", "skew_line", "ligand_stereo", "iupac_status",
            "iupac_reason": see :meth:`mace.Complex.GetIUPACDescriptor`;
          - "trex", "trex_status", "trex_reason": see
            :meth:`mace.Complex.GetTREX`.
    '''

    def __init__(self, stereomers, numConfs = 1, maxAttempts = 10,
                 rmsThresh = -1, randomSeed = -1, maxAttemptsContradict = 2):
        self._SetRecords([self._GetRecord(X, numConfs, maxAttempts, rmsThresh, randomSeed,
                                          maxAttemptsContradict) for X in stereomers])


    @classmethod
    def FromRecords(cls, records):
        '''Creates the results from records of single stereomers'''
        search = cls([])
        search._SetRecords(records)

        return search


    def _SetRecords(self, records):
        '''Sets the records and their relative energies'''
        self.records = records
        Es = [r['E_min'] for r in self.records if r['E_min'] is not None]
        for r in self.records:
            if r['E_min'] is not None:
                r['E_rel'] = r['E_min'] - min(Es)


    @staticmethod
    def _GetRecord(X, numConfs = 1, maxAttempts = 10, rmsThresh = -1, randomSeed = -1,
                   maxAttemptsContradict = 2):
        '''Tries to generate 3D coordinates of a stereomer and returns its
        record (without "E_rel")'''
        t0 = time.time()
        failure = None
        bounds_ok = None
        retried = False
        try:
            bounds_ok = StereomerSearch._CheckBounds(X)
            attempts = maxAttempts
            if bounds_ok is False and maxAttemptsContradict:
                attempts = min(maxAttempts, maxAttemptsContradict)
            X.AddConformers(numConfs = numConfs, maxAttempts = attempts,
                            rmsThresh = rmsThresh, randomSeed = randomSeed)
        except Exception as e:
            # an error for one stereomer must not stop the search
            text = str(e).strip().splitlines()
            failure = f'{type(e).__name__}: {text[0] if text else ""}'
        n = X.GetNumConformers()
        flags = tuple(getattr(X, 'rule_flags', ()))
        if not n and failure is None and not flags and bounds_ok is not False \
           and getattr(X, 'maxEmbedIterations', 0):
            # a stereomer that breaks no rule must not be lost because of
            # the iteration limit: one more round with the RDKit default
            limit = X.maxEmbedIterations
            X.maxEmbedIterations = 0
            try:
                X.AddConformers(numConfs = numConfs, maxAttempts = maxAttempts,
                                rmsThresh = rmsThresh, randomSeed = randomSeed)
            except Exception as e:
                text = str(e).strip().splitlines()
                failure = f'{type(e).__name__}: {text[0] if text else ""}'
            X.maxEmbedIterations = limit
            retried = True
            n = X.GetNumConformers()
        E_min = None
        if n:
            X.OrderConfsByEnergy()
            E_min = X.GetConfEnergy(0)
            failure = None
        elif failure is None:
            failure = getattr(X, '_last_embedding_failure', None) or \
                      '3D generation failed'
            if bounds_ok is False:
                failure += '; distance bounds contradict each other'
        record = {'complex': X,
                  'rule_flags': flags,
                  'n_confs': n, 'E_min': E_min, 'E_rel': None,
                  'failure': failure, 'bounds_ok': bounds_ok,
                  'retried': retried,
                  'time': time.time() - t0}
        try:
            stereo = X.GetStereoInfo()
        except Exception:
            stereo = {}
        for key in ('family_code', 'equivalent_codes', 'mirror_code', 'chiral', 'mirror_dropped'):
            record[key] = stereo.get(key)
        record.update(X._GetIUPACSummary())
        record.update(X._GetTREXSummary())

        return record


    @staticmethod
    def _CheckBounds(X):
        '''Checks if the distance bounds of the complex satisfy the triangle
        inequality (None if the complex cannot be prepared for embedding)'''
        if X.err_init:
            return None
        if not X._embedding_prepared:
            X._SetEmbedding()
        
        return bool(DG.DoTriangleSmoothing(np.array(X._boundsMatrix, dtype = float)))
    
    
    def __len__(self):
        return len(self.records)


    @property
    def stereomers(self):
        '''List[Complex]: all stereomers, with or without 3D coordinates'''
        return [r['complex'] for r in self.records]


    def GetFeasible(self, maxRelEnergy = None, obeyRules = False):
        '''Returns the stereomers for which 3D coordinates were generated

        Arguments:
            maxRelEnergy (Optional[float]): if set, drops stereomers whose
                lowest energy exceeds that of the best stereomer by more
                than this value, kcal/mol. The energies are force-field
                energies with restraint penalties: a rough measure of strain;
            obeyRules (bool): if True, drops stereomers that break an
                empirical rule.

        Returns:
            List[Complex]: stereomers in the order of the records
        '''
        Xs = []
        for r in self.records:
            if not r['n_confs']:
                continue
            if maxRelEnergy is not None and r['E_rel'] > maxRelEnergy:
                continue
            if obeyRules and r['rule_flags']:
                continue
            Xs.append(r['complex'])

        return Xs


    def GetSummary(self):
        '''Returns one line with the numbers of the search'''
        n = len(self.records)
        n3D = len([r for r in self.records if r['n_confs']])
        flagged = [r for r in self.records if r['rule_flags']]
        text = f'{n} stereomers, 3D generated for {n3D}'
        if n - n3D:
            text += f', failed for {n - n3D}'
        if flagged:
            n3Df = len([r for r in flagged if r['n_confs']])
            text += f'; {len(flagged)} break an empirical rule ({n3Df} of them have 3D)'

        return text


    def GetTable(self):
        '''Returns the results as a text table, one line per stereomer'''
        iupac = []
        for r in self.records:
            text = ' '.join(x for x in (r.get('iupac'), r.get('skew_line'),
                                        r.get('ligand_stereo')) if x) or '-'
            if r.get('iupac_status') not in ('assigned', None):
                text += ' ?'
            iupac.append(text)
        wi = max([len(x) for x in iupac] + [5])
        w = max([len(r['family_code'] or '-') for r in self.records] + [11])
        lines = [f'#    {"IUPAC":{wi}s}  3D  confs    E_min    E_rel  {"family code":{w}s}  chiral  rules                  note']
        for i, r in enumerate(self.records):
            E_min = f'{r["E_min"]:8.2f}' if r['E_min'] is not None else '       -'
            E_rel = f'{r["E_rel"]:8.2f}' if r['E_rel'] is not None else '       -'
            flags = ','.join(r['rule_flags']) or '-'
            code = r['family_code'] or '-'
            mirror = 'yes*' if r['mirror_dropped'] else 'yes' if r['chiral'] else 'no'
            line = f'{i:<4d} {iupac[i]:{wi}s}  {"yes" if r["n_confs"] else "no":3s} {r["n_confs"]:5d} ' \
                   f'{E_min} {E_rel}  {code:{w}s}  {mirror:6s}  {flags:22s} {r["failure"] or ""}'
            lines.append(line.rstrip())
        lines.append('')
        if [r for r in self.records if r['mirror_dropped']]:
            lines.append('* the mirror image was dropped')
        reasons = sorted(set(r['iupac_reason'] for r in self.records
                             if r.get('iupac_status') not in ('assigned', None) and r.get('iupac_reason')))
        for reason in reasons:
            lines.append(f'? IUPAC descriptor: {reason}')
        lines.append(self.GetSummary())

        return '\n'.join(lines)


