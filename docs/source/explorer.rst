Comparing structures
====================

.. code-block:: bash

    epic-mace-gui campaign.db

opens a page in the browser that compares conformers and stereomers of a
:doc:`campaign database <database>`: their energies, their coordination geometry,
and their 3D structures superimposed or side by side. It needs only the package
``ase`` (``pip install "./epic-mace[db]"``) and works without an internet connection.
The database is only read, so the page can stay open while structures are generated
or optimized; new results appear within a few seconds.

.. image:: images/explorer.png
    :width: 100%
    :alt: Two stereomers of a ruthenium pincer complex superimposed, with the table of their
          differences and the energies of all stereomers

The energies in the picture are from GFN2-xTB, used in place of UMA for the example.

**Energies.** Each point is a structure, and each column a stereomer with a drawing
of its coordination sphere: donor atoms as discs, chelate rings as arcs, and η with
the number of atoms for haptic ligands. A click on a point adds the structure to the
comparison or removes it; a click on a stereomer takes its lowest structure. Up to four
structures can be compared, also from different complexes. A triangle marks a structure
with a problem: a lost donor atom, a changed coordination shape, a configuration that
differs from the descriptor, or an optimization that did not converge. *Energies*
selects UFF with the generated structures, or the optimized structures for one model,
charge and multiplicity.

**Labels.** Stereomers can have the same IUPAC descriptor and differ only in the side to which the N-H group of a
symmetric pincer ligand points (see :doc:`iupac`). The page then tells which ligands are on that side, named by their
donor atoms: "NH syn to Cl", or "NH syn to CO/Cl" if the group points between two of them. The other substituents are
"NMe" and "NR". The groups on coordinated S and Se atoms of chelate ligands are named in the same way ("SMe" or "SR"),
and if the IUPAC configuration index is not known, the label starts with the donor atoms trans to each other
("trans CO–N, Cl–H, S–S"). The label is read from the coordinates: that of a compared structure changes if the group turned over
in the optimization. If two stereomers still have the same name, the table gives their family codes.

.. warning::
    UFF energies rank the conformers of one stereomer. Between stereomers they are only a
    rough guide.

**3D structures.** *Align on* defines how the structures are placed on the reference:

- *best matching part*: as many atoms as possible closer than 0.5 Å, e.g. the pincer
  ligand of two stereomers that differ in the other ligands;
- *whole molecule*: the lowest RMSD of all atoms;
- *coordination sphere*: the lowest RMSD of the metal and the donor atoms;
- *three selected atoms*: click three atoms of one structure, e.g. N, P and P of a pincer ligand. The page finds the same
  atoms in the other structures; the table names them and gives their RMSD after the superposition. To choose other atoms
  in one of these structures, click three of its atoms in the same order. A click on a selected atom removes it, and
  *Clear* removes all. *Side by side* shows which atoms belong to which structure. Hydrogens on carbon have to be clicked in each
  structure, and three atoms on one line cannot be used.

*Mirror images* takes the mirror image of a structure if it fits better, for the
comparison of enantiomers. *PNG* saves the picture, and *XYZ* the structures with the
coordinates of the picture, for another program such as VMD.

**Table.** The button *ref* chooses the reference.

- *ΔE* is given only if it has a meaning: for the same composition, charge and method,
  and with UFF only within one complex.
- *RMSD* is the lowest one for the whole molecule without C–H hydrogens, and *Sphere RMSD*
  for the metal and the donors. They do not depend on *Align on*.
- *Shape* is the nearest ideal polyhedron with its continuous shape measure (0 is ideal).
- Differences from the reference of 0.05 Å and 5° or more are bold.

Atoms are paired by the bonds, not by their numbers. Turned phenyl rings, permuted
methyl groups and exchanged equal ligands do not increase the RMSD. If the
substituents differ, the common core of the two complexes is compared. The atom in
a metal–donor distance, e.g. P6 in Ru–P6, has its number in the reference.

On a remote machine, start ``epic-mace-gui campaign.db --no-browser`` there and
``ssh -L 8600:localhost:8600 <machine>`` on your computer, and open
http://localhost:8600.

The 3D view uses `3Dmol.js`_ [1]_, which is included.

.. [1] N. Rego, D. Koes, *Bioinformatics* **2015**, *31*, 1322–1324.
.. _3Dmol.js: https://3dmol.csb.pitt.edu/
