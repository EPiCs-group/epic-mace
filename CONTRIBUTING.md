# Contributing

## Reporting a problem

Open an issue at https://github.com/EPiCs-group/epic-mace/issues with

- the SMILES of the complex or of the ligands and the metal, and the geometry;
- the command, input file or a short script;
- what you expected and what you got (a wrong structure as xyz-file helps);
- the versions: `python -c "import mace, rdkit; print(mace.__version__, rdkit.__version__)"`.

## Changing the code

```bash
git clone https://github.com/EPiCs-group/epic-mace
cd epic-mace
pip install -e ".[rdkit,test]"
python -m pytest -n auto --dist loadscope
```

The tests take a few minutes on one core. Tests of the optional parts (GUI, T-REX, ASE) are skipped if the packages are not installed.

- The code has to run with Python 3.7 and RDKit 2020.09 as well as with the current versions; the tests are run with both for every pull request.
- Add a test for each fixed bug or new function. Use a fixed `randomSeed` where 3D structures are generated.
- Changes that affect which stereomers or structures are returned need an entry in `docs/source/changelog.rst` and, for rules and parameters, in `docs/source/parameters.rst`.
- Numbers in the code that come from a table or a paper need their source and unit.

To build the documentation:

```bash
conda env create -n mace-docs -f docs/environment.yml
conda activate mace-docs
make -C docs html
```

## Releasing

The version is in `mace/__init__.py`, `conda/epic-mace/meta.yaml` and `CITATION.cff`; `tests/test_version.py` checks that they agree.
