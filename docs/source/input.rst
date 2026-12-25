.. _input link:

Input SMILES
============

.. warning::
    This section is crucial for understanding how to get the input for any program that uses **epic-mace**,
    be it a python library, a CLI tool, or a GUI program.


SMILES specifications
---------------------

The main problem that the **epic-mace** package solves is a stereomer search and generation of 3D atomic coordinates for mononuclear metal complexes (octahedral, square-planar, tetrahedral, square-pyramidal, trigonal-bipyramidal and sandwich geometries).
Thus, any program that uses the **mace** package must receive the structure of the complex or the corresponding ligands as input. **mace** uses the `SMILES`_ notation
to describe structure of input molecules, or rather two versions: `RDKit SMILES extension`_ and `ChemAxon SMILES`_.
The reason is that these are fairly popular SMILES formats that support dative bonds used in `mace` to describe metal-ligand bonds.


SMILES requirements
-------------------

SMILES of complex or ligands must satisfy the following conditions:

    1. Donor atoms have non-zero atom map numbers describing their spatial arrangement around a central atom:

      .. image:: images/geoms_scheme.png

      If one aims to generate all stereomers and is not interested in specifying the stereochemistry of the complex, any non-zero map number can be used.

      The positions of the other geometries:

      .. list-table::
          :header-rows: 1

          * - Geometry
            - Positions
          * - ``TET``, tetrahedral
            - 1–4. Seen from position 1, the positions 2, 3, 4 run counter-clockwise
          * - ``SPY``, square-pyramidal
            - 1 is the apex; 2, 3, 4, 5 run counter-clockwise around the base (seen from the apex), so 2 is trans to 4 and 3 to 5
          * - ``TBP``, trigonal-bipyramidal
            - 1 and 5 are axial; 2, 3, 4 are equatorial, counter-clockwise seen from position 1
          * - ``SAN``, sandwich
            - 1 and 2, opposite to each other

    2. Non-**DA** atoms must have zero map numbers.

    3. Bonds between central (**CA**) and donor (**DA**) atoms are dative, directed from **DA** to **CA**.

    4. The complex contains one central atom only, and every atom is connected to it, directly or through other atoms: solvent molecules and counterions are not accepted.

    5. Substituents can be represented by dummy atoms with the isotope number equal to the number of the substituent (or R-groups for ChemAxon SMILES), e.g. ``[1*]`` for R1. Use isotope labels of other atoms only for real isotopes.

    6. Substituents must be monovalent (*may change in the future*) and cannot be bound to the central atom.

    7. **Haptic (η-type) and σ ligands** are encoded using a centroid dummy atom ``[*:N]`` (where ``N`` is the coordination position) attached to the coordinating atoms of the π-system. The dative bond goes from the centroid to the metal, and the hapticity η is determined automatically from the number of non-metal neighbours of the centroid. See :ref:`haptic link` for full details and examples.

       Example — σ-H₂ at position 6 of an octahedral complex::

           [W](<-[C-:1]#[O+])(<-[C-:2]#[O+])(<-[C-:3]#[O+])(<-[PH3:4])(<-[PH3:5])<-[*:6]([H])[H]

       Example — η²-ethylene at position 4 of a square-planar complex::

           [Pt+2](<-[Cl-:1])(<-[Cl-:2])(<-[Cl-:3])<-[*:4]([CH2])[CH2]


ChemAxon Marvin
---------------

If you are familiar with cheminformatics tools, getting SMILES will not be a problem.
Otherwise the easiest way is to use the `ChemAxon Marvin`_ chemical editor:

    1. To set map numbers, right click on the atom and select the :guilabel:`map` option.

    2. To add dummy atoms describing substituents, use the :guilabel:`R-group` option.

    3. To save the structure in SMILES format, select the molecule, right click on it and select :guilabel:`Save as`. Use ChemAxon SMILES for metal complexes and Daylight SMILES for ligands.

    .. image:: images/marvin_get_smiles.png

    4. Now the SMILES string is copied to the clipboard and can be pasted via the :kbd:`Ctrl+V` keyboard shortcut.

.. _SMILES: https://www.daylight.com/dayhtml/doc/theory/theory.smiles.html
.. _RDKit SMILES extension: https://www.rdkit.org/docs/RDKit_Book.html#smiles-support-and-extensions
.. _ChemAxon SMILES: https://docs.chemaxon.com/display/docs/smiles.md
.. _ChemAxon Marvin: https://chemaxon.com/marvin


