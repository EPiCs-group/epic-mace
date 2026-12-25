'''Completeness of the stereomer search: exact numbers of stereomers known
from theory, the labels of the empirical rules and the exhaustive search.'''

import sys

import pytest

import mace
import mace.__main__ as cli


L = {'A': '[F-:1]', 'B': '[Cl-:1]', 'C': '[Br-:1]', 'D': '[I-:1]',
     'E': '[NH3:1]', 'F': '[C-:1]#[O+]',
     'en': '[NH2:1]CC[NH2:1]', 'gly': '[NH2:1]CC(=O)[O-:1]'}
CA = {'OH': '[Ru+2]', 'SP': '[Pt+2]', 'TET': '[Zn+2]', 'TBP': '[Fe+2]', 'SPY': '[Fe+2]'}
TERPY = 'c1cc[n:1]c(-c2cccc(-c3cccc[n:1]3)[n:1]2)c1'

# geometry, ligands, stereomers counting an enantiomeric pair once / twice
COUNTS = [
    ('OH', 'AAAAAA', 1, 1), ('OH', 'AAAAAB', 1, 1), ('OH', 'AAAABB', 2, 2),
    ('OH', 'AAABBB', 2, 2), ('OH', 'AAAABC', 2, 2), ('OH', 'AAABBC', 3, 3),
    ('OH', 'AABBCC', 5, 6), ('OH', 'AAABCD', 4, 5), ('OH', 'AABBCD', 6, 8),
    ('OH', 'AABCDE', 9, 15), ('OH', 'ABCDEF', 15, 30),
    ('SP', 'AABB', 2, 2), ('SP', 'AABC', 2, 2), ('SP', 'ABCD', 3, 3),
    ('TET', 'AABC', 1, 1), ('TET', 'ABCD', 1, 2),
    ('TBP', 'AAAAA', 1, 1), ('TBP', 'AAAAB', 2, 2), ('TBP', 'AAABB', 3, 3),
    ('TBP', 'ABCDE', 10, 20),
    ('SPY', 'AAAAB', 2, 2), ('SPY', 'ABCDE', 15, 30),
    # chelates: M(en)3, M(en)2X2, M(gly)3, M(gly)2, M(en)ABCD
    ('OH', ['en', 'en', 'en'], 1, 2), ('OH', ['en', 'en', 'B', 'B'], 2, 3),
    ('OH', ['gly', 'gly', 'gly'], 2, 4), ('SP', ['gly', 'gly'], 2, 2),
    ('OH', ['en', 'A', 'B', 'C', 'D'], 6, 12),
]


@pytest.mark.parametrize('geom, ligands, n_pairs, n_all', COUNTS)
def test_number_of_stereomers(geom, ligands, n_pairs, n_all):
    X = mace.ComplexFromLigands([L[_] for _ in ligands], CA[geom], geom)
    assert len(X.GetStereomers(regime = 'CA', dropEnantiomers = True)) == n_pairs
    assert len(X.GetStereomers(regime = 'CA', dropEnantiomers = False)) == n_all


# rules as labels

def terpy_complex():
    return mace.ComplexFromLigands([TERPY, '[Cl-:1]', '[Cl-:1]', '[Cl-:1]'],
                                   '[Ru+3]', 'OH')


def test_rules_label_keeps_all_stereomers():
    X = terpy_complex()
    Xs = X.GetStereomers(regime = 'CA', rules = 'label')
    flags = sorted(x.rule_flags for x in Xs)
    assert flags == [(), ('mer-rule',), ('trans-cycle', 'mer-rule')]
    # the default removes those that break a rule
    Xs = X.GetStereomers(regime = 'CA')
    assert [x.rule_flags for x in Xs] == [()]


def test_rules_bad_value():
    with pytest.raises(ValueError, match = 'rules'):
        terpy_complex().GetStereomers(rules = 'off')


def test_rules_never_remove_all_stereomers():
    # CSD ligand of EDOBUU: two phenanthrolines joined by a long strap. The
    # trans-cycle rule with its default forbids every arrangement
    ligand = ('COc1ccc(-c2cc[n:1]c3c2ccc2c(CCc4ccc(CCc5cc[n:1]c6c5ccc5c'
              '(-c7ccc(OC)cc7)cc[n:1]c56)cc4)cc[n:1]c23)cc1')
    X = mace.ComplexFromLigands([ligand, L['F'], L['F']], '[Ru+2]', 'OH')
    with pytest.warns(UserWarning, match = 'removed all stereomers'):
        Xs = X.GetStereomers(regime = 'CA')
    assert len(Xs) > 0
    assert all('trans-cycle' in x.rule_flags for x in Xs)
    assert len(Xs) == len(X.GetStereomers(regime = 'CA', rules = 'label'))


# exhaustive search

def test_find_stereomers_reports_every_stereomer():
    search = terpy_complex().FindStereomers(regime = 'CA', randomSeed = 42)
    assert len(search) == 3
    by_flags = {r['rule_flags']: r for r in search.records}
    # meridional isomer: no rule broken, 3D generated, lowest energy
    mer = by_flags[()]
    assert mer['n_confs'] == 1 and mer['failure'] is None
    assert mer['E_rel'] == 0
    # facial isomer: breaks the rule; if embedded, it is strained
    fac = by_flags[('mer-rule',)]
    assert fac['n_confs'] == 0 or fac['E_rel'] > 10
    # terminal pyridines trans to each other: impossible, reported as failed
    trans = by_flags[('trans-cycle', 'mer-rule')]
    assert trans['n_confs'] == 0 and trans['failure']
    # selections
    assert mer['complex'] in search.GetFeasible()
    assert search.GetFeasible(obeyRules = True) == [mer['complex']]
    assert search.GetFeasible(maxRelEnergy = 10.0) == [mer['complex']]
    assert trans['complex'] not in search.GetFeasible()
    # report
    table = search.GetTable()
    assert len(table.splitlines()) == 6
    assert '3 stereomers' in search.GetSummary()


def test_find_stereomers_survives_an_error(monkeypatch):
    X = mace.ComplexFromLigands([L['A'], L['A'], L['B'], L['B']], '[Pt+2]', 'SP')
    calls = []
    def broken(self, *args, **kwargs):
        calls.append(1)
        if len(calls) == 1:
            raise RuntimeError('boom')
        return real(self, *args, **kwargs)
    real = mace.Complex.AddConformers
    monkeypatch.setattr(mace.Complex, 'AddConformers', broken)
    search = X.FindStereomers(regime = 'CA', randomSeed = 1)
    assert len(search) == 2
    assert search.records[0]['failure'] == 'RuntimeError: boom'
    assert search.records[1]['n_confs'] == 1


def test_cli_exhaustive(monkeypatch, tmp_path, capsys):
    argv = ['epic-mace', str(tmp_path), '--name', 'terpy', '--geom', 'OH',
            '--CA', '[Ru+3]', '--regime', 'CA', '--exhaustive',
            '--num-confs', '1', '--ligands', TERPY] + ['[Cl-:1]']*3
    monkeypatch.setattr(sys, 'argv', argv)
    cli.main()
    assert '3 stereomers' in capsys.readouterr().out
    report = (tmp_path / 'terpy' / 'terpy_stereomers.txt').read_text()
    assert 'mer-rule' in report and 'trans-cycle' in report
    assert len(list((tmp_path / 'terpy').glob('*.xyz'))) >= 1


def test_contradicting_bounds_get_fewer_attempts(monkeypatch):
    attempts = []
    real = mace.Complex.AddConformers
    def spy(self, *args, **kwargs):
        attempts.append(kwargs['maxAttempts'])
        return real(self, *args, **kwargs)
    monkeypatch.setattr(mace.Complex, 'AddConformers', spy)
    search = terpy_complex().FindStereomers(regime = 'CA', randomSeed = 42,
                                            maxAttempts = 6)
    by_flags = {r['rule_flags']: r for r in search.records}
    # meridional isomer: consistent bounds, full number of attempts
    assert by_flags[()]['bounds_ok'] is True
    # outer pyridines trans to each other: bounds contradict each other
    trans = by_flags[('trans-cycle', 'mer-rule')]
    assert trans['bounds_ok'] is False
    assert 'distance bounds contradict' in trans['failure']
    assert sorted(set(attempts)) == [2, 6]
    assert attempts[search.records.index(trans)] == 2
    # the reduction can be switched off
    attempts.clear()
    terpy_complex().FindStereomers(regime = 'CA', randomSeed = 42,
                                   maxAttempts = 6, maxAttemptsContradict = 0)
    assert set(attempts) == {6}


def test_rule_conforming_stereomer_is_retried_without_iteration_limit(monkeypatch):
    limits = []
    real = mace.Complex.AddConformers
    def limited(self, *args, **kwargs):
        limits.append((self.rule_flags, self.maxEmbedIterations))
        if self.maxEmbedIterations:
            return None # as if every attempt ran out of iterations
        return real(self, *args, **kwargs)
    monkeypatch.setattr(mace.Complex, 'AddConformers', limited)
    search = terpy_complex().FindStereomers(regime = 'CA', randomSeed = 42)
    by_flags = {r['rule_flags']: r for r in search.records}
    mer = by_flags[()]
    assert mer['retried'] and mer['n_confs'] == 1 and mer['failure'] is None
    assert ((), 0) in limits
    assert mer['complex'].maxEmbedIterations == 50
    # stereomers that break a rule are not retried
    assert not any(r['retried'] for r in search.records if r['rule_flags'])
    assert all(limit == 50 for flags, limit in limits if flags)
