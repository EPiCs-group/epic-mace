.. _iupac link:

IUPAC stereodescriptors
=======================

Every stereomer gets the stereodescriptor of the IUPAC nomenclature of
coordination compounds, e.g. ``OC-6-32-C``: the polyhedral symbol, the
configuration index and the chirality symbol. It is the name of the
stereomer for a chemist; the family code (see :ref:`numbering link`) remains
the name that is stable within a family of complexes, and the two are
derived independently from the same description of the stereomer: the
positions of its donor atoms.

The rules are those of Section IR-9.3 of the IUPAC Recommendations 2005 [1]_
(the "Red Book"); the subsection is given beside each rule below. Full IUPAC
names are not generated.

Supported: square-planar (``SP-4``), octahedral (``OC-6``), tetrahedral
(``T-4``), trigonal-bipyramidal (``TBPY-5``) and square-pyramidal (``SPY-5``)
centres whose positions are all occupied by donor atoms. For other geometries and for
complexes with haptic ligands only the descriptors of the ligands are
reported (status "unsupported").


What is assigned
----------------

.. list-table::
    :header-rows: 1
    :widths: 22 18 60

    * - Descriptor
      - Red Book
      - Rule
    * - polyhedral symbol
      - IR-9.3.2.1
      - ``SP-4`` for the geometry SP, ``OC-6`` for OH, ``T-4`` for TET,
        ``TBPY-5`` for TBP, ``SPY-5`` for SPY. The symbol states the
        geometry the complex was built with; it is not derived from the
        conformer
    * - priority numbers of the donor atoms
      - IR-9.3.5.2
      - CIP sequence rules 1 (atomic number) and 2 (mass number), explored
        from the donor atom outwards; 1 is the highest priority. Donor atoms
        that the rules do not separate have equal numbers
    * - primes
      - IR-9.3.5.3
      - identical polydentate ligands, or symmetry-related fragments of one
        polydentate ligand, are told apart by primes; 1 precedes 1', which
        precedes 2
    * - configuration index, SP-4
      - IR-9.3.3.3
      - the priority number of the atom *trans* to the atom of priority 1;
        if there is a choice, the larger number
    * - configuration index, OC-6
      - IR-9.3.3.4
      - first digit: the number of the atom *trans* to the atom of priority
        1 (the larger one if there is a choice); these two atoms are the
        reference axis. Second digit: the number of the atom *trans* to the
        atom of the highest priority in the plane perpendicular to the axis
        (again the larger one)
    * - chirality symbol C/A, OC-6
      - IR-9.3.4.4, IR-9.3.4.8
      - the plane is viewed from the atom of priority 1 on the reference
        axis; starting from the atom of the highest priority in the plane,
        the clockwise and anticlockwise sequences of priority numbers are
        compared; the one that is lower at the first difference gives C
        (clockwise) or A (anticlockwise). Achiral arrangements get no symbol
    * - chirality symbol R/S, T-4
      - IR-9.3.4.2
      - a tetrahedral centre has no configuration index. It is viewed with
        the donor atom of the lowest priority pointing away: R if the other
        three follow clockwise from the highest priority to the lowest, S if
        anticlockwise. No symbol if two donor atoms have the same priority
    * - configuration index, TBPY-5
      - IR-9.3.3.6
      - the priority numbers of the two axial donor atoms, the lower first
    * - chirality symbol C/A, TBPY-5
      - IR-9.3.4.5
      - the plane is viewed from the axial atom of the higher priority: C if
        the three atoms of the plane follow clockwise from the highest
        priority to the lowest, A if anticlockwise. No symbol if the two
        axial atoms, or two atoms of the plane, have the same priority
    * - configuration index, SPY-5
      - IR-9.3.3.5
      - first digit: the priority number of the apical atom. Second digit:
        the number of the atom *trans* to the atom of the highest priority
        in the base (the larger one if there is a choice)
    * - chirality symbol C/A, SPY-5
      - IR-9.3.4.6
      - the base is viewed from the apical atom, and the clockwise and
        anticlockwise sequences are compared as for the plane of an
        octahedron
    * - skew-line symbol
      - IR-9.3.4.11 - IR-9.3.4.13
      - ``Delta`` or ``Lambda`` for tris(bidentate) and cis-bis(bidentate)
        octahedral complexes only, from the two skew lines through the donor
        atoms of the chelate rings; a right-handed helix is Delta. It is
        determined from the geometry, independently of C/A
    * - descriptors of the ligands
      - (CIP)
      - R/S of stereocentres and E/Z of double bonds of the coordinated
        ligands, with the numbers of the atoms in the output (see
        :ref:`numbering link`). They are assigned by RDKit to the complex
        with the bonds to the central atom counted as ordinary bonds, so the
        central atom is a substituent of a donor atom

The priority numbers are obtained from the constitution of the complex by the
CIP rules; they are never taken from a canonical rank of the atoms.

The examples of the Red Book are part of the tests of the package
(``tests/test_iupac.py``):

.. list-table::
    :header-rows: 1
    :widths: 50 50

    * - Complex
      - Descriptors
    * - cis- and trans-[PtCl\ :sub:`2`\ (NH\ :sub:`3`)\ :sub:`2`]
      - ``SP-4-2``, ``SP-4-1``
    * - [Mabcd], [Pt(MeCN)Cl\ :sub:`2`\ (py)] (IR-9.3.3.3)
      - ``SP-4-2``, ``SP-4-3``, ``SP-4-4``; ``SP-4-1``, ``SP-4-3``
    * - fac- and mer-[CoCl\ :sub:`3`\ (NH\ :sub:`3`)\ :sub:`3`]
      - ``OC-6-22``, ``OC-6-21``
    * - [CoBr\ :sub:`2`\ (en)(NH\ :sub:`3`)\ :sub:`2`]\ :sup:`+` (IR-9.3.4.8, Example 4)
      - ``OC-6-32-C`` and its mirror image ``OC-6-32-A``
    * - [Ru(CO)ClH(PMe\ :sub:`2`\ Ph)\ :sub:`3`] (IR-9.3.4.8, Example 5)
      - ``OC-6-24-A`` and its mirror image ``OC-6-24-C``
    * - bis(tridentate), iminodiacetate (IR-9.3.5.3, Examples 1-3)
      - ``OC-6-1'1'``, ``OC-6-2'1'``, ``OC-6-11'``
    * - linear tetradentate with two monodentate ligands (IR-9.3.5.3, Examples 4-6)
      - ``OC-6-2'2``, ``OC-6-32``, ``OC-6-1'3``
    * - [Fe(CO)\ :sub:`3`\ (PPh\ :sub:`3`)\ :sub:`2`] with axial phosphanes
        (IR-9.3.3.6), [Mabcde] with b and e axial
      - ``TBPY-5-11``; ``TBPY-5-25``
    * - [PdBr\ :sub:`2`\ (PR\ :sub:`3`)\ :sub:`3`] with apical bromide
        (IR-9.3.3.5)
      - ``SPY-5-12``
    * - [Mabcd], tetrahedral (IR-9.3.4.2)
      - ``T-4-R`` and ``T-4-S``
    * - [Co(en)\ :sub:`3`]\ :sup:`3+`, cis-[CoCl\ :sub:`2`\ (en)\ :sub:`2`]\ :sup:`+`
      - Delta and Lambda: the same for all orientations, reversed in the mirror image


Usage
-----

.. code-block:: python

    >>> import mace
    >>> X = mace.Complex('[Cl-:1]->[Ru+2](<-[P:2](C)(C)c1ccccc1)(<-[C-:3]#[O+])(<-[H-:4])'
    ...                  '(<-[P:5](C)(C)c1ccccc1)<-[P:6](C)(C)c1ccccc1', 'OH')
    >>> D = X.GetIUPACDescriptor()
    >>> D['descriptor'], D['status']
    ('OC-6-24-A', 'assigned')
    >>> [(item['element'], item['priority']) for item in D['priorities']]
    [('H', '4'), ('Cl', '1'), ('C', '3'), ('P', '2'), ('P', '2'), ('P', '2')]

:meth:`mace.Complex.GetIUPACDescriptor` returns a dictionary:

- **polyhedral_symbol**, **configuration_index**, **chirality_symbol**, and
  **descriptor**, the three joined;
- **skew_line**: "Delta", "Lambda" or None;
- **priorities**: for each donor atom its number in the output, element,
  position in the polyhedron and priority number with primes;
- **ligands**: CIP labels of the ligands with the numbers of the atoms, and
  Rp or Sp for planar-chiral ferrocenyl rings (:doc:`ferrocenyl`);
- **unlabelled_atoms**: atoms whose configuration is not expressed by any
  descriptor (see below);
- **text**: everything in one line, e.g. ``OC-6-3'2-C Delta 9S,12S``;
- **status** and **reason**: see below;
- **primes_by_convention**: see below;
- **verified**: only if a conformer is given.

The descriptors describe the *intended* configuration: the positions of the
donor atoms given by their labels. ``X.GetIUPACDescriptor(confId)`` assigns
them once more from the coordinates of the conformer (*trans* pairs from the
angles, the sense of rotation from the actual vectors) and sets **verified**
to True if the result is the same.

The descriptors are also written:

- by the command-line tool: to the terminal, to the first columns of
  ``<name>_isomers.csv`` (``iupac``, ``skew_line``, ``ligand_stereo``,
  ``iupac_status``, ``iupac_reason``), and to ``<name>_conformers.csv``
  (``iupac``, ``iupac_verified``);
- to the comment line of xyz-files (key ``iupac``, with ``verified`` for the
  conformer; not in the legacy numbering mode);
- to the records and the table of an exhaustive search
  (:ref:`exhaustive link`).

The names of xyz-files do not change. With the option ``--iupac-suffix`` the
descriptor is added to them, a prime is written as "p":

.. code-block:: text

    $ epic-mace ./ --name Co_en2_Cl2 --geom OH --CA "[Co+3]" \
        --ligands "[NH2:1]CC[NH2:1]" "[NH2:1]CC[NH2:1]" "[Cl-:1]" "[Cl-:1]" \
        --regime CA --get-enantiomers --num-confs 3 --iupac-suffix
    Co_en2_Cl2: found 3 isomers
      iso0  OC-6-2'2-A Delta
      iso1  OC-6-2'2-C Lambda
      iso2  OC-6-12'
    $ ls Co_en2_Cl2
    Co_en2_Cl2_iso0_OC-6-2p2-A.xyz  Co_en2_Cl2_iso1_OC-6-2p2-C.xyz  Co_en2_Cl2_iso2_OC-6-12p.xyz


Status of a descriptor
----------------------

.. list-table::
    :header-rows: 1
    :widths: 18 82

    * - Status
      - Meaning
    * - assigned
      - all descriptors are assigned
    * - incomplete
      - the descriptor is assigned but does not define the stereomer
        completely: see **reason**
    * - unresolved
      - the priority numbers (or the positions) of the donor atoms are not
        known. The polyhedral symbol, the known priority numbers and the
        descriptors of the ligands are given; the configuration index and
        the chirality symbol are None
    * - unsupported
      - another geometry or a haptic ligand

Three cases need attention.

**Configuration relative to the polyhedron.** A coordinated atom can have a
configuration that exists only relative to the arrangement of the other
ligands and is not a CIP stereocentre: the N-H group of a symmetric
P-N-P pincer ligand has two equivalent arms, but points to one or the other
side of the complex. Such atoms are listed in **unlabelled_atoms**, the
status is "incomplete", and stereomers that differ only in them have the same
descriptor: the nine stereomers of Ru(PNP)H\ :sub:`2`\ (PR\ :sub:`3`) (both
enantiomers of the chiral ones counted) get five descriptors. Use the family code to tell them apart. The page of
:doc:`explorer` adds a label to the descriptor, e.g. "OC-6-52, NH syn to Cl", which is not a part of the
IUPAC nomenclature.

**Chirality that the priority numbers do not show.** If the chirality of a
stereomer comes only from the way its donor atoms are linked (e.g. a
macrocycle that wraps around the metal), the arrangement of the priority
numbers is achiral and no chirality symbol can be assigned; the stereomer and
its mirror image have the same descriptor, and the status is "incomplete".

**Donor atoms that differ only in stereochemistry.** CIP rules 3-5 are not
implemented. If two donor atoms have the same constitution but belong to
ligands of different configuration (e.g. (*R*)- and (*S*)-propane-1,2-diamine
in one complex), their order is not known and the status is "unresolved". The same
holds for the two S atoms of an S-N-S pincer ligand if one is *R* and the other *S*.
The label on the page of :doc:`explorer` then starts with the donor atoms trans to each
other.


Conventions and limitations
---------------------------

- **Choice of the primed ligand.** The Red Book primes one of the identical
  ligands (or fragments) "arbitrarily". In most cases the index does not
  depend on the choice. Where it does (Example 5 of IR-9.3.5.3:
  ``OC-6-32``, the other choice gives ``OC-6-2'3``), EPiC-MACE examines all
  choices and takes the one that gives the largest index, in line with the
  rule of the largest number of IR-9.3.3.4; this reproduces the example.
  **primes_by_convention** is True for such stereomers.
- **Which fragments are primed.** Primes are given to the donor atoms of each
  of several identical polydentate ligands, and to symmetry-related fragments
  of a single ligand if each fragment has two or more donor atoms (the halves
  of a linear tetradentate ligand). Symmetry-related arms with one donor atom
  (ethane-1,2-diamine, the ends of a linear tridentate ligand, the arms of a
  tripodal ligand) get no primes, as in Example 4 of IR-9.3.4.8. The Red Book
  gives no general rule for ligands of higher denticity; check the primes of
  such complexes (e.g. of the edta type) before using them in a name.
- **Several starting atoms.** If several atoms in the plane have the highest
  priority, the lowest sequence of all is taken for the chirality symbol
  (this is needed to reproduce Example 5 of IR-9.3.4.8).
- **Delocalized bonds.** An atom with a double bond gets a duplicate atom; in
  aromatic rings and in delocalized fragments (carboxylate, acetylacetonate,
  N-heterocyclic carbenes) the duplicate has the mean atomic number of the
  atoms that bear the double bond in the resonance structures, as in the
  example of a coordinated pyridine in IR-9.3.5.2. In a charged delocalized
  fragment the Lewis structure is a matter of choice (which oxygen atom of a
  carboxylate bears the charge, which nitrogen atoms of a porphyrin dianion);
  there all conjugated bonds of the fragment are taken as bonds of the order
  1.5, which can differ from a strict treatment of one Lewis structure in the
  remote parts of a ligand. The two oxygen atoms of
  acetylacetonate are therefore equivalent, although the stereomer search may
  list fac and mer arrangements of the C=O and C-O ends (see the parameter
  ``maxResonanceStructures``).
- **The index is not always unique.** Different diastereomers can have the
  same configuration index and chirality symbol; this is a property of the
  nomenclature: for example, arrangements of a macrocyclic ligand with
  equivalent donor atoms that differ in which of them are neighbours in the
  ring. The family code is always unique.
- **Five-coordinate and tetrahedral centres.** The Red Book gives the
  priming convention only with examples of octahedral centres; the same
  primes are used here for chelate ligands in ``T-4``, ``TBPY-5`` and
  ``SPY-5`` centres, and the largest index is taken as above. This is a
  convention of EPiC-MACE. A trigonal bipyramid and a square pyramid
  interconvert easily (Berry pseudorotation) and real structures lie in
  between: the polyhedral symbol is that of the requested geometry. When a
  descriptor is verified against a conformer, the two donor atoms with the
  widest bond angle (at least 150°) are taken as the axis of a trigonal
  bipyramid, and the atom without a *trans* partner as the apex of a square
  pyramid; a conformer that has left the requested polyhedron is reported as
  not verified.
- Not implemented: other polyhedra, CIP rules 3-5 for donor atoms, skew-line symbols of ring
  conformations (δ/λ).


Isotopes of donor atoms
-----------------------

The position of a donor atom is stored in its isotope field (RDKit perceives
stereochemistry from isotopes, not from atom map numbers). A genuine isotope
of a donor atom is now kept in the same field as "position + 100 x mass
number": ``[15NH3:1]`` and ``[2H-:1]`` stay nitrogen-15 and deuteride in all
stereomers, in the SMILES of the comment line of xyz-files (``[1503NH3:3]``)
and in the comparison of complexes, and they take part in the priority
numbers (CIP rule 2).

One case is ambiguous: an isotope whose mass number equals the label
(``[2H-:2]``, ``[3H-:3]``) is read as an unlabelled hydride at that position,
as it was written by version 0.5. Give such an atom another label,
or write the field explicitly: ``[202H-:2]``.


.. [1] N. G. Connelly, T. Damhus, R. M. Hartshorn, A. T. Hutton,
   *Nomenclature of Inorganic Chemistry. IUPAC Recommendations 2005*,
   RSC Publishing, Cambridge, 2005, Section IR-9.3 (IR-9.3.2 polyhedral
   symbols, IR-9.3.3 configuration index, IR-9.3.4 absolute configuration,
   IR-9.3.5 priority numbers and the priming convention).
