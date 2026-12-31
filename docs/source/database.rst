Campaigns in a database
=======================

A campaign with many complexes gives hundreds of xyz-files. **epic-mace** can
write all structures to one `ASE database`_ instead: a single SQLite file that
can be searched by complex, stereomer, energy or composition, and from which the
structures can be optimized with UMA (see :doc:`gui`) or GFN2-xTB and compared (see :doc:`explorer`). An interrupted
optimization can be continued, and several jobs can work on the same file.

.. code-block:: bash

    pip install "./epic-mace[db]"         # database only
    pip install "./epic-mace[db,xtb]"     # with GFN2-xTB (Linux, macOS)
    pip install "./epic-mace[db,uma]"     # with UMA (Python 3.11 or later)


Generating structures
---------------------

Add ``--db`` to the command, or ``db: campaign.db`` to the input file (with
``--input``, other options of the command are ignored):

.. code-block:: bash

    epic-mace --db campaign.db --name Co_en2_Cl2 --geom OH --CA "[Co+3]" \
              --ligands "[NH2:1]CC[NH2:1]" "[NH2:1]CC[NH2:1]" "[Cl-:1]" "[Cl-:1]"

The structures are added to the file, and no xyz-files and tables are written.
Runs for other complexes can add to the same file. A complex that is already
there with the same settings is skipped, so an interrupted run with many
substituents can be repeated, also with new substituents in the list. If the
name is there with other settings, the run stops before the generation.


Optimization
------------

.. code-block:: bash

    epic-mace-db optimize campaign.db --lowest 1
    epic-mace-db optimize campaign.db --select "name=Co_en2_Cl2,iso=0" --fmax 0.02
    epic-mace-db status campaign.db

``--lowest N`` takes N conformers of each stereomer with the lowest UFF energies,
``--select`` a selection in the syntax of ``ase db``. Each result is a new row;
the generated structure is not changed. The checks are those of the graphical
interface: lost donor atoms, the IUPAC descriptor and the shape of the
coordination polyhedron.

**Charge and multiplicity** are the fields ``total_charge`` and ``multiplicity`` of
every structure, generated or optimized, and the optimization reads them from
there. The charge is the sum of the formal charges in the SMILES. The multiplicity
is the one given with ``--multiplicity`` when the structures are generated, or else
the *lowest possible one*, which is wrong for high-spin complexes. It can be
corrected later in the file, or for one run of the optimization:

.. code-block:: bash

    epic-mace --db campaign.db --multiplicity 5 --name Fe_complex ...
    ase db campaign.db kind=conformer,name=Fe_complex -k multiplicity=5
    epic-mace-db optimize campaign.db --select name=Fe_complex --multiplicity 3

A multiplicity that the number of electrons does not allow is refused. ``epic-mace-db
status`` lists the values of each complex. For another charge (e.g. an oxidized
complex in the same geometry) use ``optimize --charge``, which also sets the
column ``charge`` of ASE; a change of the key ``total_charge`` in the file does not.

**GFN2-xTB** [1]_ is a fast semiempirical method. It runs on an ordinary CPU and needs
no model download and no account:

.. code-block:: bash

    epic-mace-db optimize campaign.db --lowest 1 --model GFN2-xTB

It uses the package ``tblite``. There is no pip package of it for Windows; ``conda install -c
conda-forge tblite-python ase`` works there as well. ``GFN1-xTB`` is also available. A
conformer can have results of several methods, and their energies are never compared with
each other. ``tblite`` uses all cores; if several jobs share a machine, set
``OMP_NUM_THREADS=1`` for each.

.. warning::
    Do not compare spin states with GFN2-xTB. For [Fe(H\ :sub:`2`\ O)\ :sub:`6`]\ :sup:`2+`,
    which is high-spin, it gives a lower energy for the singlet than for the quintet by about 2 eV
    (generated geometry).

**Continuing.** Run the same command again. Conformers that have a result for the
same model, charge, multiplicity and ``--fmax`` are skipped; another value of these
gives an additional result. ``--retry`` repeats optimizations that failed or did
not converge. An optimization that was interrupted starts again from the generated
structure.

**Several jobs** can run the same command on one file at the same time: each
conformer is reserved by the job that optimizes it. A job stopped with Ctrl-C or
``SIGTERM`` frees its conformer. After a hard kill (``SIGKILL``, power failure) the
conformer stays "running" and is taken over by a run started at least 15 minutes
after the last sign of life; ``--stale-after 0`` takes it over at once, if you know that no
other job is running.

.. warning::
    SQLite needs working file locks, which some network drives do not have. Try it
    with two short jobs first, or give each job a file of its own on a local disk.


Search for conformers with CREST
--------------------------------

**epic-mace** generates conformers from random starting coordinates and ranks them with UFF.
CREST_ [2]_ searches the energy surface of GFN2-xTB with metadynamics instead. This is much slower
(minutes to hours for one stereomer) but finds conformers that UFF misses or
puts too high. It is a separate program for Linux and macOS (on Windows it runs in
the Windows Subsystem for Linux):

.. code-block:: bash

    conda install -c conda-forge crest
    epic-mace-db optimize campaign.db --select "name=Ru_PNP,iso=0" --model GFN2-xTB
    epic-mace-db crest campaign.db --select "name=Ru_PNP,iso=0" --effort quick

One search is done for each stereomer that has a conformer in the selection. It starts
from the lowest conformer that is optimized with the same xTB method or, if there is none, from
the lowest one of UFF. ``--effort`` is ``normal``, ``quick``, ``squick`` or ``mquick``,
from the longest to the shortest search. ``--ewin`` (6 kcal/mol) is the highest relative energy with
the xTB method. Conformers that are low with DFT can be above it: use a higher value, for example 10, if
none may be missed.

A complex can rearrange in such a search: a donor atom leaves the metal, is inverted
and comes back, or small ligands change their places. The distances between the metal and the donor
atoms are therefore held near their values during the search. The structures of CREST are then optimized without
restraints and compared with the starting one. Structures that have lost a donor atom, have another
arrangement of the donor atoms or another configuration of the ligand are not
stored, nor are those that are already in the database for the same method and state
(RMSD below 0.1 Å); the printed line tells how many there were of each. Equal donor atoms may change their
places, for example the two double bonds of norbornadiene: this is the same stereomer.

The new conformers are rows of the kind ``optimized`` with ``source=crest``. Their numbers
``conf`` continue those of the stereomer. :doc:`explorer` marks them with "CREST".
``rmsd``, ``E_start`` and ``n_steps`` belong to the optimization after CREST. An interrupted
search starts from the beginning; everything else in "Continuing" and "Several
jobs" applies here too. ``--threads`` limits the number of CPU cores.

Another build of CREST can be used with ``--crest PATH``, if it knows the options of version 3.


Conformers for DFT
------------------

A search gives more conformers than one wants to calculate with DFT, and many of them end in
the same minimum. ``filter`` marks those that are worth the calculation:

.. code-block:: bash

    epic-mace-db filter campaign.db --model GFN2-xTB --max 50%
    epic-mace-db export campaign.db for_dft --select selected=True

It works in two steps for each stereomer:

1. Conformers closer than ``--rmsd`` (0.1 Å) to a lower one are duplicates and are left out. Equal atoms are
   exchanged for the comparison, and hydrogen atoms on carbon are not compared. Structures that did
   not converge or have changed their stereochemistry are left out, too.
2. With ``--max``, the others are put in an order. The first one has the lowest energy. Each next
   one differs most from all those before it, where 10 kcal/mol of energy count as much as 1 Å. The first
   N conformers, or a share of them such as ``50%``, are selected.

The idea to combine the RMSD and the energy is that of Finta, Kalikadien and Pidko [3]_, who cluster
conformers by these two numbers. Here the RMSD between each two conformers is used instead of the one to the
lowest conformer, and the scale is the same for every complex.

A longer selection contains the shorter one. Calculate a first part, and continue with a higher ``--max`` if the last
calculations still give new structures of low energy. The key ``priority`` has the number in the
order. The printed line tells how far the conformers left out are from the selected ones.

.. warning::
    Do not select conformers by the energy of UFF or xTB alone. Relative energies of xTB do not follow those of DFT
    [3]_: in the test below, the conformers within 3 kcal/mol of the lowest one with GFN2-xTB did not lead to
    the most stable structure in 5 of 10 complexes. ``--ewin`` sets such a limit. There is none by default, and it is
    meant for a method that you have compared with DFT for your complexes. For the same reason use ``optimize --lowest`` only for a quick look.

Nothing is deleted: the rows get the key ``selected``, which works in ``--select`` of all commands,
and ``left_out`` with the reason. :doc:`explorer` shows the conformers that are left out in a lighter
color. A new run replaces the marks.

.. note::
    A selection can miss a stable structure. In a test, 225 CREST conformers of ten complexes of Rh, Pd and Pt
    were all optimized with a machine-learned potential for ωB97M-V, in place of DFT. ``--max 50%`` with the
    structures of GFN2-xTB meant 82 calculations. They gave the most stable structure within 0.5 kcal/mol for 9 of the
    10 complexes, against 7 to 8 for the same number chosen at random. About a quarter of the groups of
    structures within 3 kcal/mol was missed. The penalty for the energy was chosen with the same
    complexes. Without ``--max`` nothing but duplicates is left out.

The structures of another method can be filtered as well (``--model``, or ``--model UFF`` for the generated ones), and
``optimize --from MODEL --select selected=True`` continues with UMA from the selected structures of that model.


Contents of the database
------------------------

=================  ============================================================
``kind``           Row
=================  ============================================================
``conformer``      generated structure
``no_conformers``  stereomer for which no 3D structure was found, without
                   atoms; the reason is in ``failure``
``optimized``      optimization of the conformer in row ``start_id``;
                   ``status`` is done, failed (see ``error``), running or
                   interrupted. The last three have the starting geometry.
                   With ``source=crest``: conformer found by the search in
                   row ``crest_id``, without ``start_id``
``crest``          search for conformers with CREST from the structure in
                   row ``start_id``; ``status`` as above, ``n_found``,
                   ``n_new``, ``effort`` and ``e_window``
=================  ============================================================

=============================================  ================================
Keys of all rows with atoms                    Meaning
=============================================  ================================
``name``, ``iso``, ``conf``, ``geom``          complex, numbers of the stereomer
                                               and conformer, geometry
``iupac``, ``skew_line``, ``ligand_stereo``,   descriptors, see :doc:`iupac`,
``trex``, ``family_code``, ``chiral``          :doc:`trex` and :doc:`numbering`
``E_UFF``, ``dE_UFF``                          UFF energy and the same relative
                                               to the lowest one of the
                                               complex, **kcal/mol**
``iupac_verified``                             the coordinates have the
                                               configuration of ``iupac``
``total_charge``, ``multiplicity``             used for the optimization
=============================================  ================================

=============================================  ================================
Keys of optimized rows                         Meaning
=============================================  ================================
``energy``, ``fmax``                           columns of ASE: energy, **eV**,
                                               and largest force, eV/Å
``E_start``                                    energy before the optimization, eV
``converged``, ``n_steps``, ``rmsd``           rmsd from the generated
                                               structure in Å
``n_lost_donors``, ``shape_check``,            checks, see :doc:`gui`
``shape_start``, ``cshm_start``,
``shape``, ``cshm``
``model``, ``task``, ``fmax_target``           settings
``selected``, ``left_out``, ``similar_to``     result of ``filter``: yes or no,
                                               the reason, and the row of the
                                               selected structure next to it
``priority``                                   order of the conformers for a
                                               calculation, with
                                               ``filter --max``
=============================================  ================================

.. note::
    Use ``total_charge``, not the column ``charge`` of the table that ``ase db`` prints:
    ASE (3.30) shows 0.000 there for every structure. The value in the file is
    right, also for a selection such as ``charge=1`` and on the page of a structure
    in the browser.

A key without a value is absent. The tools of ASE work with the file:

.. code-block:: bash

    ase db campaign.db kind=optimized,shape_check=kept \
        -c name,iso,conf,total_charge,multiplicity,energy -s energy
    ase db campaign.db -w      # viewer in the browser; needs "pip install flask"
    ase gui campaign.db@kind=optimized

ASE does not store bonds. The xyz block of MACE, which has them, is kept in the data
of each row, and the complex can be restored in Python:

.. code-block:: python

    from ase.db import connect
    from mace import _db

    row = connect('campaign.db').get(kind = 'optimized', name = 'Co_en2_Cl2', iso = 0, status = 'done')
    X = _db.ComplexFromRow(row)
    print(X.GetIUPACDescriptor(row.conf)['text'], row.energy)

``mace._db.OptimizeDatabase`` accepts any ASE calculator with ``calculator = ...``.


Importing xyz-files
-------------------

Structures that exist as xyz-files of **epic-mace** can be added to a database, for example to compare
them on the page of :doc:`explorer`:

.. code-block:: bash

    epic-mace-db import campaign.db "folder with results"
    epic-mace-gui campaign.db

The folder is searched with its subfolders. It has to contain the files with the generated structures
(``<name>_iso<i>.xyz`` or ``<name>_iso<i>_<descriptor>.xyz``) and can contain structures optimized with UMA or
xTB from Python, from the page of :doc:`gui` or with ``export``. They are recognised by the results in the
comment line, and ``_iso<i>`` and ``_conf<c>`` in the name of the file tell from which structure they started.
The files are not changed. Files that cannot be used are listed with the reason. The command can be repeated when there
are new results: what the database has already is skipped.

The files have the energies but not the forces, so the column ``fmax`` of the tables is empty for imported
structures. ``--fmax`` tells the convergence threshold that the optimizations had (0.05 eV/Å by default);
``optimize`` with the same settings then skips them.


Export
------

.. code-block:: bash

    epic-mace-db export campaign.db results
    epic-mace-db export campaign.db results --select "kind=optimized,converged=True"

writes the files that the run without a database would have written
(``<name>/<name>_iso<i>.xyz`` and the tables), and the optimized structures as
``optimized/<name>_iso<i>_conf<c>_<model>.xyz`` with the table
``<database>_optimized.csv``. Its
``dE_kcal`` compares the exported structures of one complex with the same charge,
multiplicity and model.

Ferrocenyl ligands need ``GFN1-xTB``, see :doc:`ferrocenyl`.

.. [1] C. Bannwarth, S. Ehlert, S. Grimme, *J. Chem. Theory Comput.* **2019**, *15*, 1652–1671.
.. [2] P. Pracht *et al.*, *J. Chem. Phys.* **2024**, *160*, 114110.
.. [3] S. Finta, A. V. Kalikadien, E. A. Pidko, *J. Chem. Theory Comput.* **2025**, *21*, 5334,
   `doi:10.1021/acs.jctc.5c00303 <https://doi.org/10.1021/acs.jctc.5c00303>`_.

.. _CREST: https://github.com/crest-lab/crest
.. _ASE database: https://docs.ase-lib.org/ase/db/db.html
