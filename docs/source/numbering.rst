.. _numbering link:

Atom numbering and family codes
===============================

A screening pipeline reads properties at fixed atom numbers (a charge on the
metal, a metal-donor distance, a buried volume around a donor atom) and
compares the same stereomer across many complexes. This needs two things from
the generated structures: the same atom must have the same number in every
structure of a series, and the same stereomer must have the same name. Both
are described here.


Order of atoms
--------------

Atoms are written to xyz-files (and returned by
:meth:`mace.Complex.GetOutputAtoms`) in the order of the **template** of the
complex:

.. list-table::
    :header-rows: 1
    :widths: 5 35 60

    * - #
      - Atoms
      - Order
    * - 1
      - central atom
      - atom 0
    * - 2
      - donor atoms, including hydrides and centroids of haptic ligands (``X``)
      - by the canonical rank of the atom in the complex without stereo labels
    * - 3
      - other atoms of the core, except hydrogens
      - ligand by ligand (ligands in the order of their first donor atoms), then by the canonical rank
    * - 4
      - hydrogens of the core
      - in the order of the atoms that bear them
    * - 5
      - substituents
      - site by site; inside a substituent by the distance from the core, then its hydrogens. A substituent H is the atom of its site.
    * - 6
      - hydrogens of Cp and arene rings added on export
      - last

The order does not depend on the stereomer: all stereomers of a complex have
the same atom at each number. It does not depend on the way the complex was
written either (order of ligands, order of atoms in SMILES), since the
canonical rank is computed from the molecular graph.

For a complex without substituents the whole complex is the core. For a
series built from one core with R-sites, blocks 1–4 are the same for all
substituents, so **the atoms of the core have the same numbers in the whole
series**:

.. code-block:: python

    import mace

    core = mace.ComplexFromLigands(
        ['[1*]c1cc[n:1]c(c1)-c1cc([1*])cc[n:2]1',
         '[1*]c1cc[n:3]c(c1)-c1cc([1*])cc[n:4]1',
         '[Cl-:5]', '[Cl-:6]'], '[Ru+2]', 'OH')
    core = mace.MolFromSmiles(mace.MolToSmiles(core.mol))
    for smiles in ('[*][H]', '[*]C', '[*]OC', '[*]C(F)(F)F'):
        mol, template = mace.Template.FromCore(core, {'R1': mace.MolFromSmiles(smiles)})
        X = mace.ComplexFromMol(mol, 'OH')
        X.SetTemplate(template)
        for Y in X.GetStereomers('CA'):
            info = Y.GetNumbering()
            # info['n_core'] == 39 for all of them:
            # atom 0 is Ru, atoms 1-2 are Cl, 3-6 are N, 7-26 are C of the
            # bipyridines, 27-38 are their H; the substituents start at 39

The command-line tool does this for every run with substituents.
:meth:`mace.Complex.GetNumbering` returns the order and its description:
``n_core`` (the number of atoms in blocks 1–4), ``n_donors``, ``sites``
(numbers of the atoms of each substituent), and two lists that mark the limits
of what a graph can tell:

- ``equivalent``: groups of atoms that a symmetry of the stereomer swaps
  (the two chlorides of a *trans* isomer, the fluorines of a CF\ :sub:`3`
  group). The choice inside a group is arbitrary: nothing in the structure of
  the complex tells these atoms apart.
- ``ambiguous``: hydrogens that stand for a substituent R = H on an atom that
  has another hydrogen (R-site on a CH\ :sub:`2` group). Which of the
  hydrogens is "the substituent" is not defined.

The internal order of atoms of a :class:`mace.Complex` (``mol``, ``mol3D``)
is not changed, the template order is a view of it. The comment line of an
xyz-file stores the correspondence (``numbering.order``), and
:func:`mace.ComplexFromXYZFile` uses it to restore the complex: reading a file
and writing it again gives the same file.


Family code
-----------

:meth:`mace.Complex.GetFamilyCode` returns the name of the stereomer in terms
of the template, e.g. ``OH:123645|9+``:

- the geometry;
- for each donor atom in the order of the template (atoms 1, 2, ...), the
  position of the coordination polyhedron that it occupies. The positions are
  those of the donor labels in the input (see :doc:`input`);
- after ``|``, the parity of each stereocentre of the ligands (``+`` or
  ``-``, with the template number of the atom; coordinated N, P,
  S and Se atoms included), relative to the template numbers of its neighbours;
- after a second ``|``, the configuration of each double bond with defined
  stereo (``c`` or ``t`` for the neighbours with the lowest numbers).

One stereomer can be written in many equivalent ways: the polyhedron can be
rotated, and symmetric ligands can be mapped onto the template in several
ways. The code is the smallest one over all proper rotations of the
polyhedron and all mappings, so it is unique: **two stereomers have the same
code only if they are identical**. Within a series built from one core, the
same code means the same arrangement of the core, whatever the substituents
are.

A member of a series can be more symmetric than the others: with R1 = R2 the
two halves of a ligand become equal, and two arrangements of the core that
differ for R1 ≠ R2 become one stereomer. Its family code is the smaller of
the two codes, and :meth:`mace.Complex.GetStereoInfo` lists both in
``equivalent_codes``. So the rule for matching stereomers across a series is:
a stereomer of one member corresponds to a stereomer of another member if
the family code of one of them is among the ``equivalent_codes`` of the
other. For members of the same symmetry this is the equality of family
codes.

.. warning::

    The family code is an EPiC-MACE convention. It is not an IUPAC
    stereodescriptor: it is built on the template numbers of atoms, not on
    CIP priorities. This is deliberate. CIP priorities change with
    substituents, so an IUPAC descriptor of the same arrangement can differ
    between two members of a series, as R/S labels do between analogues.

:meth:`mace.Complex.GetStereoInfo` returns the code together with
``equivalent_codes``, the code of the mirror image (``mirror_code``), the flag ``chiral`` (the two codes
differ), and ``mirror_dropped``.


Order of stereomers and choice of the enantiomer
------------------------------------------------

:meth:`mace.Complex.GetStereomers` and :meth:`mace.Complex.FindStereomers`
return the stereomers sorted by their family codes, so isomer *k* of one
member of a series is isomer *k* of another member with the same set of
stereomers.

With ``dropEnantiomers = True``, the enantiomer with the smaller code is
kept, and ``mirror_dropped`` of the kept one is ``True``; its ``mirror_code``
is the code of the enantiomer that was dropped. Both diastereomers of a
complex with a ligand of fixed configuration are kept: their mirror images
contain the other enantiomer of the ligand and are not stereomers of the
complex.

Neither the order nor the choice depends on the way the complex was written.


Tables of the command-line tool
-------------------------------

Each run writes two tables to the output directory:

- ``<name>_isomers.csv``: one line per stereomer of each complex of the run,
  including those without conformers: number of the isomer (as in the name of
  its xyz-file), family code, equivalent codes, code of the mirror image, ``chiral``,
  ``mirror_dropped``, broken empirical rules, number of conformers, lowest
  energy and energy relative to the best stereomer of the complex, reason of
  a failure, path of the xyz-file;
- ``<name>_conformers.csv``: one line per structure written to an xyz-file:
  isomer, family code, file, number of the frame in the file, index of the
  conformer, energy.

The comment line of each structure of an xyz-file contains the same
description (``stereo``) and the order of atoms (``numbering``).


Previous behaviour
------------------

Up to version 0.5, atoms were written in the order of the canonical SMILES
of each stereomer, the stereomers were listed as generated, and of two
enantiomers the one generated first was kept. To get this back, set

.. code-block:: python

    mace.Complex.numbering = 'legacy'

or ``--numbering legacy`` on the command line (``numbering: legacy`` in the
input file). The xyz-files are then the same as before, without the
``numbering`` and ``stereo`` fields. This setting is independent of the
``profile`` (see :doc:`parameters`), which controls the rules of 3D
generation. Names of xyz-files are the same in both modes. Files written by
previous versions are read as before.


Limitations
-----------

- Tautomers and resonance structures are different graphs, except for the
  cases that the comparison of complexes normalizes (coordinated carbenes,
  carboxylates bound by both oxygens).
- A complex with more than 200 000 equivalent mappings of the template
  (several tens of freely rotating symmetric groups that the graph cannot
  tell apart) gets a warning: its code is then not guaranteed to be the
  smallest one (``canonical`` is ``False`` in :meth:`mace.Complex.GetStereoInfo`).
