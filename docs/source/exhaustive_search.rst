.. _exhaustive link:

Exhaustive stereomer search
===========================

The stereomer search has two parts. The **enumeration** permutes the donor
atoms over the positions of the coordination polyhedron and removes duplicates
by symmetry; it is exact. Two **empirical rules** then remove arrangements
that a ligand is assumed not to adopt:

- the *trans-cycle rule*: two neighbouring donor atoms of a chelate cannot be
  trans to each other, unless the chelate ring has at least ``minTransCycle``
  atoms;
- the *meridional rule*: three donor atoms with a rigid one in the middle
  must be meridional (see :doc:`parameters`).

The rules look at the 2D structure only. They are right for most ligands, and
wrong for some. The exhaustive search does not let them remove anything: it
generates all stereomers, tries to generate 3D coordinates for each of them,
and reports what happened. Whether a ligand can fold into an arrangement is
then decided by the geometry, and the rules are kept as labels.


Python
------

.. code-block:: python

    import mace

    terpy = 'c1cc[n:1]c(-c2cccc(-c3cccc[n:1]3)[n:1]2)c1'
    X = mace.ComplexFromLigands([terpy, '[Cl-:1]', '[Cl-:1]', '[Cl-:1]'], '[Ru+3]', 'OH')
    search = X.FindStereomers(regime = 'CA', randomSeed = 42)
    print(search.GetTable())

.. code-block:: text

    #    IUPAC    3D  confs    E_min    E_rel  family code  chiral  rules                  note
    0    OC-6-33  yes     1    91.36    30.92  OH:123456    no      mer-rule
    1    OC-6-21  yes     1    60.43     0.00  OH:124356    no      -
    2    OC-6-31  no      0        -        -  OH:124365    no      trans-cycle,mer-rule   distance-geometry embedding failed; distance bounds contradict each other

    3 stereomers, 3D generated for 2, failed for 1; 2 break an empirical rule (1 of them have 3D)

Stereomer 1 is the meridional isomer. Stereomer 0 is the facial one: it can be
built, but it is 31 kcal/mol higher. Stereomer 2 would need the two outer
pyridines trans to each other and cannot be built at all. The stereomers are
sorted by their family codes (see :ref:`numbering link`); "yes*" in the column
"chiral" marks a chiral stereomer whose mirror image was dropped. The first
column is the IUPAC stereodescriptor (see :ref:`iupac link`); "?" after it
means that it is incomplete or not assigned, and the reason is given under the
table.

:meth:`mace.Complex.FindStereomers` returns a :class:`mace.StereomerSearch`
object:

- ``search.records``: one record per stereomer with the complex, the broken
  rules, the number of conformers, the lowest energy, the energy relative to
  the best stereomer, the reason of a failure, and the family code with the
  other fields of :meth:`mace.Complex.GetStereoInfo`;
- ``search.stereomers``: all stereomers, with or without 3D coordinates;
- ``search.GetFeasible(maxRelEnergy = None, obeyRules = False)``: the
  stereomers that have 3D coordinates, optionally only those within an energy
  window or those that break no rule;
- ``search.GetSummary()`` and ``search.GetTable()``: the report.

The energies are force-field energies that include the penalties of the
restraints (see :doc:`parameters`). Between stereomers of one complex they are
a rough measure of strain, not relative stabilities.

The rules can also be used as labels without 3D generation:
``X.GetStereomers(rules = 'label')`` returns all stereomers, and the
``rule_flags`` attribute of each tells which rules it breaks. With the default
``rules = 'filter'`` the stereomers that break a rule are removed, with one
exception: if this would remove all of them, they are all returned
with a warning.


Command line
------------

.. code-block:: bash

    epic-mace ./ --name RuCl3_terpy --geom OH --ligands "c1cc[n:1]c(-c2cccc(-c3cccc[n:1]3)[n:1]2)c1" "[Cl-:1]" "[Cl-:1]" "[Cl-:1]" --CA "[Ru+3]" --regime CA --exhaustive

or ``exhaustive: true`` in the input file. The xyz-files of the stereomers
with 3D coordinates are written as usual, and the table above is written to
``RuCl3_terpy/RuCl3_terpy_stereomers.txt``. The numbers of the stereomers in
the table are those of the xyz-files. ``--mer-rule`` has no effect in this
mode, and ``--trans-cycle`` only changes the labels.


Cost and what to expect
-----------------------

An impossible stereomer is found out by failing: every attempt of the
embedding has to give up first. Failures take more than nine tenths of the
time of the search, so three measures keep them short:

- the iterations of one embedding attempt are limited
  (``maxEmbedIterations``, 50 by default instead of ten per atom in RDKit);
- if the distance bounds of a stereomer contradict each other (the triangle
  inequality cannot be satisfied), it gets ``maxAttemptsContradict`` attempts
  (2 by default) instead of ``maxAttempts``. A contradiction is not a proof
  that the stereomer is impossible: about one in five of such stereomers can
  still be built with distortions, and those are found in the first attempts;
- a stereomer that breaks no rule is never given up because of these limits:
  if it got no 3D coordinates, it is tried again without the iteration limit
  (``retried`` in its record).

The ``bounds_ok`` field of a record tells whether the bounds were consistent.

On 300 complexes of ligands from the CSD (octahedral and square-planar, the
free positions filled with CO, ``regime = 'CA'``, one conformer), 882
stereomers were enumerated; 319 break no rule and 563 break one:

.. list-table::
    :header-rows: 1

    * -
      - RDKit 2026.09
      - RDKit 2020.09
    * - break no rule, 3D generated
      - 319 of 319
      - 319 of 319
    * - break a rule, 3D generated
      - 285 of 563
      - 342 of 563
    * - of those, within 10 kcal/mol of the best stereomer
      - 29
      - 29
    * - of those, within 25 kcal/mol
      - 44
      - 44
    * - time per complex, one core
      - 2 s
      - 3 s

The stereomers that break a rule and are within 10 kcal/mol belong to 27
complexes (RDKit 2026.09): there the rules hide a stereomer that is not
strained according to the force field. The two RDKit versions differ in the
strained stereomers, because the old embedding accepts more distorted
structures.
