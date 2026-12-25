'''The version is written in several files, they have to agree'''

import os, re

import pytest

import mace


_ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))


@pytest.mark.parametrize('path, pattern', [
    ('conda/epic-mace/meta.yaml', r'set version = "(.+?)"'),
    ('CITATION.cff', r'(?m)^version: (.+)$'),
    ('docs/source/changelog.rst', r'=\n\n(.+)\n-')
])
def test_version(path, pattern):
    path = os.path.join(_ROOT, path)
    if not os.path.exists(path):
        pytest.skip('not in the source distribution')
    with open(path, 'r', encoding = 'utf-8') as inpf:
        assert re.search(pattern, inpf.read()).group(1) == mace.__version__
