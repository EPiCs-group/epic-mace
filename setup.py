import re

import setuptools

with open('README.md', 'r', encoding = 'utf-8') as inpf:
    long_description = inpf.read()

with open('mace/__init__.py', 'r', encoding = 'utf-8') as inpf:
    version = re.search(r"__version__ = '(.+?)'", inpf.read()).group(1)

setuptools.setup(
      name = 'epic_mace',
      version = version,
      description = 'Stereomer search and 3D structure generation for mononuclear metal complexes',
      long_description = long_description,
      long_description_content_type = 'text/markdown',
      license = 'GPLv3+',
      classifiers = [
        'Development Status :: 4 - Beta',
        'Intended Audience :: Science/Research',
        'License :: OSI Approved :: GNU General Public License v3 or later (GPLv3+)',
        'Operating System :: OS Independent',
        'Programming Language :: Python :: 3',
        'Programming Language :: Python :: 3 :: Only',
        'Topic :: Scientific/Engineering :: Chemistry',
      ],
      keywords = 'stereomers 3D embedding geometry complex',
      url = 'https://github.com/EPiCs-group/epic-mace',
      project_urls = {
          'Documentation': 'https://epic-mace.readthedocs.io/en/latest/',
          'Source': 'https://github.com/EPiCs-group/epic-mace',
          'Issues': 'https://github.com/EPiCs-group/epic-mace/issues',
          'Changelog': 'https://epic-mace.readthedocs.io/en/latest/source/changelog.html',
      },
      author = 'Ivan Yu. Chernyshov, Evgeny A. Pidko',
      author_email = 'ivan.chernyshoff@gmail.com, e.a.pidko@tudelft.nl',
      packages = setuptools.find_packages(include = ['mace', 'mace.*']),
      package_data = {'mace.gui': ['static/*']},
      entry_points = {
          'console_scripts': [
              'epic-mace = mace.__main__:main',
              'epic-mace-quickstart = mace._cli_quickstart:main',
              'epic-mace-gui = mace.gui.__main__:main',
              'epic-mace-db = mace._cli_db:main'
          ]
      },
      install_requires = [
          'numpy',
          'pyyaml'
      ],
      # RDKit is required, but it is not listed in install_requires: pip does
      # not see an RDKit installed with conda (older versions) and would
      # install a second copy. "pip install epic-mace[rdkit]" installs it.
      extras_require = {
          'rdkit': ['rdkit'],
          'test': ['pytest', 'pytest-xdist'],
          # local web interface (epic-mace-gui)
          'gui': ['streamlit>=1.50', 'py3Dmol'],
          # campaigns in an ASE database (epic-mace --db, epic-mace-db)
          'db': ['ase>=3.26'],
          # geometry optimization with GFN2-xTB (no wheels for Windows: use
          # tblite-python from conda-forge)
          'xtb': ['ase>=3.26', 'tblite>=0.4'],
          # geometry optimization with the UMA potential (fairchem-core
          # brings torch; the model weights need a Hugging Face account)
          'uma': ['ase>=3.26', 'fairchem-core>=2.0'],
      },
      python_requires = '>=3.7'
)
