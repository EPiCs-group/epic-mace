"""Shared test configuration: deterministic conformer generation.

The tests call ``AddConformer`` / ``AddConformers`` without a seed. RDKit then
draws a new random seed on every call, so a test could pass or fail from one
run to the next. For the duration of the test session, an unseeded call
(``randomSeed == -1``) gets a seed derived from

- the complex (canonical SMILES and geometry), and
- the number of unseeded calls already made on that object.

The seed therefore does not depend on the order in which tests run. A test
that passes its own ``randomSeed`` is left untouched. Library behaviour outside
the test session is unchanged.
"""

import zlib

import pytest
from rdkit import Chem

from mace import Complex


# Fixed offset of the test-suite seeds; not a scientific parameter.
BASE_SEED = 20261218


def _unseeded_call_seed(complex_obj):
    '''Returns the seed for the next unseeded call on the given complex'''
    key = f'{Chem.MolToSmiles(complex_obj.mol)}|{complex_obj.geom}'
    n_calls = getattr(complex_obj, '_test_unseeded_calls', 0)
    complex_obj._test_unseeded_calls = n_calls + 1
    # blocks of 1000 seeds: AddConformer uses one seed per attempt
    return (BASE_SEED + zlib.crc32(key.encode()) + 1000 * n_calls) % 2147483647


@pytest.fixture(scope = 'session', autouse = True)
def seeded_conformer_generation():
    '''Replaces unseeded conformer generation by a deterministic one'''
    original = Complex.AddConformer

    def add_conformer(self, clearConfs = True, useRandomCoords = True,
                      maxAttempts = 10, randomSeed = -1):
        if randomSeed == -1:
            randomSeed = _unseeded_call_seed(self)
        return original(self, clearConfs = clearConfs,
                        useRandomCoords = useRandomCoords,
                        maxAttempts = maxAttempts, randomSeed = randomSeed)

    Complex.AddConformer = add_conformer
    yield
    Complex.AddConformer = original
