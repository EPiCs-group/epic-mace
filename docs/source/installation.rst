Installation
============

**epic-mace** needs Python 3.7 or later and `RDKit`_ 2020.09 or later. It is
tested with the oldest supported versions (Python 3.7, RDKit 2020.09) and with
the current RDKit; versions in between are not tested regularly.


From source
-----------

The current version is installed from the repository. With **pip** in a virtual
environment:

.. code-block:: bash

    python -m venv mace-env
    source mace-env/bin/activate
    git clone https://github.com/EPiCs-group/epic-mace
    pip install "./epic-mace[rdkit]"

or with **conda** (`download`_, `install`_):

.. code-block:: bash

    conda create -n mace -c conda-forge python=3.12 rdkit numpy pyyaml
    conda activate mace
    git clone https://github.com/EPiCs-group/epic-mace
    pip install ./epic-mace

.. warning::
    RDKit is not in the requirements list of the package, because pip does not
    always see an RDKit installed by conda and would install a second copy.
    Install RDKit beforehand, or use ``[rdkit]`` as in the first example.

Optional parts are installed in the same way:

- ``pip install "./epic-mace[gui]"``: the graphical interface (:doc:`gui`);
- ``pip install "./epic-mace[db]"``: campaigns in a database (:doc:`database`);
- ``pip install "./epic-mace[gui,uma]"``: the graphical interface and geometry
  optimization with UMA (Python 3.11 or later);
- ``pip install "./epic-mace[db,xtb]"``: a database and geometry optimization with GFN2-xTB;
- ``conda install -c conda-forge crest``: the program CREST for a deeper search for conformers with GFN2-xTB
  (Linux, macOS; :doc:`database`);
- the package for the T-REX notation is installed separately, see :doc:`trex`.


Released packages
-----------------

The packages on PyPI and conda (version 0.5.0 and earlier) are older than this
documentation and lack most of the features described here. They need exactly
Python 3.7 and RDKit 2020.09: with later RDKit versions they return too few
stereomers for complexes with chiral donor atoms, and 3D generation fails more
often (see the :doc:`changelog`). To install them with conda:

.. code-block:: bash

    conda create -n mace -c conda-forge python=3.7 rdkit=2020.09
    conda install -n mace -c grimgenius epic-mace
    conda activate mace

or with pip in a conda environment with RDKit 2020.09:

.. code-block:: bash

    conda create -n mace -c conda-forge python=3.7 rdkit=2020.09
    conda activate mace
    pip install epic-mace


.. _RDKit: https://www.rdkit.org/
.. _download: https://www.anaconda.com/download
.. _install: https://docs.anaconda.com/anaconda/install/
