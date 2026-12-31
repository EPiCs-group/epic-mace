=====================================
Welcome to epic-mace's documentation!
=====================================

.. raw:: html
   :file: source/3D/epic_mace_3D.html


.. toctree::
   :hidden:
   :maxdepth: 2
   :caption: Before you start

   source/when_to_use
   source/installation
   source/input
   source/haptic_ligands
   source/ferrocenyl
   source/view_structures


.. toctree::
   :hidden:
   :maxdepth: 2
   :caption: How To
   
   source/cookbook
   source/cli
   source/gui
   source/database
   source/explorer
   source/exhaustive_search
   source/numbering
   source/iupac
   source/trex


.. toctree::
   :hidden:
   :maxdepth: 2
   :caption: Documentation
   
   source/api
   source/parameters
   source/changelog


**epic-mace** (MACE = MetAl Complexes Embedding) is an open source python library and command-line tool for the automated screening and discovery of metal complexes.
The software is developed by `Ivan Chernyshov`_ as part of the `Evgeny Pidko Group`_ in the `Department of Chemical Engineering`_ at `TU Delft`_.
It finds the possible stereomers of mononuclear metal complexes and generates 3D coordinates for them, as starting points for quantum-chemical computations.
Ligands with up to six donor atoms are supported, and the package is well suited for screening pipelines in homogeneous catalysis.
In the benchmark of the `paper`_, 3D structures were generated for more than 99% of the complexes of 2178 ligands from the CSD.

.. note::
    **epic-mace** is not related to the machine-learned interatomic potential MACE (``mace-torch``).
    Both packages are imported as ``mace``, so install them in separate environments.


Main features
=============

1. Stereomer search for octahedral and square-planar complexes; tetrahedral, square-pyramidal, trigonal-bipyramidal and sandwich geometries are built in as well.
2. Generation of 3D atomic coordinates, including instruments for conformer sampling.
3. Support for haptic (η²–η⁶) and σ ligands (Kubas-type H₂, alkene, Cp, arene, etc.).
4. Modification of ligands with predefined substituents.
5. Generation of geometry of coordinated ligands for `molSimplify`_.
6. Reproducible :doc:`atom numbering </source/numbering>` of a series of complexes and a canonical code of each stereomer.
7. :doc:`IUPAC stereodescriptors </source/iupac>` and export to the :doc:`T-REX line notation </source/trex>`.
8. :doc:`Exhaustive stereomer search </source/exhaustive_search>` that tries to build every arrangement instead of removing some by empirical rules.
9. Three interfaces:

    - Python package for computational pipelines (:doc:`cookbook </source/cookbook>`);
    - :doc:`command-line tool </source/cli>` for routine tasks;
    - :doc:`graphical interface </source/gui>` in the browser, with optional geometry optimization by the UMA potential.

10. :doc:`Campaigns in one database file </source/database>` instead of many xyz-files, with resumable geometry optimization, and a page to :doc:`compare the structures </source/explorer>`.


Useful links
============

1. `GitHub`_
2. `PyPI package`_
3. `conda package`_
4. `Performance testing`_
5. `CLI examples`_
6. Data of the `paper`_ at 4TU.ResearchData: `data set`_ and `archived code`_

Contact: Evgeny Pidko, e.a.pidko@tudelft.nl; problems and questions are welcome as `issues`_.


Indices and tables
==================

* :ref:`genindex`
* :ref:`search`

.. _Ivan Chernyshov: https://github.com/IvanChernyshov
.. _Evgeny Pidko Group: https://www.tudelft.nl/en/faculty-of-applied-sciences/about-faculty/departments/chemical-engineering/principal-scientists/evgeny-pidko/evgeny-pidko-group
.. _Department of Chemical Engineering: https://www.tudelft.nl/en/faculty-of-applied-sciences/about-faculty/departments/chemical-engineering/
.. _TU Delft: https://www.tudelft.nl/en/
.. _molSimplify: https://molsimplify.mit.edu/
.. _paper: https://doi.org/10.1021/acs.jctc.3c01313
.. _data set: https://doi.org/10.4121/539c7137-c285-4543-be11-e230a4fca8b7
.. _archived code: https://doi.org/10.4121/7a53ad3c-73b2-401a-b9a4-e4def0aa71e3
.. _issues: https://github.com/EPiCs-group/epic-mace/issues
.. _GitHub: https://github.com/EPiCs-group/epic-mace
.. _PyPI package: https://pypi.org/project/epic-mace/
.. _conda package: https://anaconda.org/grimgenius/epic-mace
.. _Performance testing: https://github.com/EPiCs-group/epic-mace/blob/master/performance/README.ipynb
.. _CLI examples: https://github.com/EPiCs-group/epic-mace/tree/master/examples
