Model parameters and acceptance rules
=====================================

This page states the numerical parameters and rules that decide which 3D
structures **epic-mace** returns. Each of them affects the results. They are
empirical choices; unless stated otherwise they have not been benchmarked
against experimental or quantum-chemical structures.

Units
-----

All energies are force-field (UFF, RDKit) energies in **kcal/mol**. They
include the penalty terms of the constraints listed below, so they are not
physical conformer energies; use them only to rank conformers of the same
stereomer. Distances are in Å, angles in degrees.

The defaults of the conformer selection are therefore:

- relative-energy window (``dE``, ``--e-rel-max``): 25 kcal/mol;
- two conformers are treated as one if their energies differ by less than
  0.1 kcal/mol (``dropCloseEnergy``, ``--drop-close-energy``).

Metal–donor distances
---------------------

- **Target for a classical donor atom:** sum of the covalent radii of the
  central atom and the donor atom. The radii are those of the CCDC table
  "Elemental Data and Radii" (version of 23.02.2019).
- **Target for a haptic ligand** (distance from the central atom to the
  centroid of the coordinating atoms):

  =========  ======================  =================================
  Hapticity  Metal–centroid (Å)      Centroid–atom (Å)
  =========  ======================  =================================
  η²         1.85                    0.55 (H₂), 0.67 (C–C)
  η³         2.00                    1.20
  η⁴         2.00                    1.15
  η⁵         from the metal radius   1.21
  η⁶         from the metal radius   1.40
  =========  ======================  =================================

  For η⁵ and η⁶ rings the metal–carbon distance is the sum of the covalent
  radii of Cordero et al., see :doc:`haptic_ligands`. The other values are the
  same for every metal. The ``legacy_v06`` profile uses 1.90 Å (η⁵) and 1.75 Å
  (η⁶) for every metal.

- The covalent-radius sums are long for some donors (for example Ru–P
  2.51 Å). The generated distances are starting values for a subsequent
  geometry optimization.
- **Force constant of the metal–donor distance restraint** (as passed to the
  RDKit UFF distance constraint):

  - 50000 (``kML``) for classical donors of a complex that has no haptic
    ligand, and for the centroids of η⁵ and η⁶ rings (not in the
    ``legacy_v06`` profile). The distance is then held almost exactly at the
    target;
  - 5000 (``kRing``) for the distances between the metal and the carbon atoms of
    η⁵ and η⁶ rings, which keep the ring flat and perpendicular to the axis;
  - 500 (``kXL``) for the centroids of other haptic ligands, and for classical
    donors of a complex that has at least one haptic ligand.

Embedding bounds
----------------

For a complex without a haptic ligand, the distance bounds used by distance
geometry are built from the targets above:

- central atom – donor: target ± 0.10 Å;
- donor – donor: distance that follows from the two targets and the ideal
  angle of the polyhedron (or the chelate bite angle below), ± 0.15 Å.

For a complex with a haptic ligand, all donors are placed on a shell of 2.0 Å
around the central atom, and the bounds of the haptic ligand follow from the
table above.

The bounds that RDKit derives for atom pairs on different sides of the central
atom (shortest path of up to four bonds through it) depend on the RDKit
version and can contradict the template. Their upper bounds are removed; their
lower bounds are kept if the matrix stays consistent, and every second
embedding attempt then runs without them. With RDKit 2023.09 and later the
central atom, the donors and the helper dummies are also fixed at the template
positions during embedding. A conformer that is the mirror image of the
requested arrangement is reflected, if the complex has no tetrahedral
stereocentres. None of this applies in the ``legacy_v06`` profile.

Angles at the central atom
--------------------------

- Ideal angles of the polyhedron (90° and 180° for the octahedron, and so on).
- **Chelate bite angle.** For two neighbouring donor atoms of the same chelate
  ring, in a complex without a haptic ligand, the target angle is 72° for a
  four-membered chelate ring and 83° for a five-membered one (ring size counts
  the central atom). Larger rings keep the ideal angle. Force constant: 200
  (``kChel``).
- Force constants of angle restraints are in kcal/mol per radian squared; the
  penalty is k·Δθ², whatever the RDKit version. RDKit itself changed the
  penalty of its angle restraint between versions 2020.09 (½·k·Δθ², Δθ in
  radians) and 2021.09 (k·Δθ², Δθ in degrees); **epic-mace** measures the
  convention of the installed RDKit and converts.
- The restraints of donor–central atom–donor angles use half of the tabulated
  constants (``kZ-LXL``, ``kE-LXL``, ``kChel``), which is their strength in
  version 0.6 with RDKit 2020.09.

Donor atoms and ligands
-----------------------

- M–L–A angles at a classical donor atom L (force constant 200, ``kXLA``):
  180° if the donor has one neighbour A besides the metal (CO, nitriles),
  120° for sp² donors with two (pyridines, carbenes), and 109.5° for sp³ donors
  and donors with three. If the only neighbour is an sp² atom (carboxylates,
  imidates) the target is 130° with the force constant 80 (``kXLO``).
- Bonds and angles inside the ligands use the native UFF terms. Only where UFF
  has no parameters are they replaced by a restraint: sums of the covalent
  radii for bonds (``kLA``), 120° or 109.5° for angles at sp² and sp³ atoms
  (``kALA``).
- Haptic centroids have no angle terms of this kind; the distances of the table
  above fix the ligand.

Acceptance of a conformer
-------------------------

A generated conformer is kept only if all of the following hold:

1. the coordination polyhedron has the requested arrangement of donor atoms;
2. the force-field minimization converged;
3. the energy is finite and below 10\ :sup:`6` kcal/mol;
4. every classical donor atom lies within limits around its target distance
   *d*: *d* ± max(0.70 Å, 0.30 *d*), with a lower limit of at least 0.5 Å, and
   narrower limits for some elements:

   =======  ==================  ==================
   Donor    Lower limit (Å)     Upper limit (Å)
   =======  ==================  ==================
   H        at least 1.30       general rule
   N        at least 1.50       at most *d* + 0.40
   P        at least 2.00       at most *d* + 0.25
   S        at least 1.80       at most *d* + 0.60
   =======  ==================  ==================

   Metal–centroid distances of haptic ligands are not checked;
5. no two atoms separated by three or more bonds are closer than half of the
   sum of their van der Waals radii (for example, a hydrogen atom pushed into
   the central atom). Not applied in the ``legacy_v06`` profile.

A rejected attempt is repeated until ``maxAttempts`` is reached, or the time limit
``maxEmbedTime`` (seconds for one conformer, no limit by default).

In constrained embedding, a conformer is also rejected if an atom of the core is
more than 1 Å from its place, for example because a Cp ring is mirrored.

Classification rules
--------------------

- **Meridional rule** (``merRule`` of :meth:`mace.Complex.GetStereomers`).
  Three donor atoms A–B–C, where B shares a chelate ring with A and another
  with C, are forced into a meridional arrangement (A trans to C) if both
  conditions hold:

  - B is rigid: an sp² carbon or nitrogen, a carbene carbon, or an anionic
    nitrogen bonded to an sp² carbon or nitrogen;
  - the two chelate arms are short: with *i* and *j* the numbers of single
    bonds between the non-donor atoms of the arms B–A and B–C,
    *i* + *j* < 4. (Version 0.6 and the ``legacy_v06`` profile also apply the
    rule if one is 3 and the other is 0 or 1; an arm with three single bonds
    closes a chelate ring of seven or more atoms, which is flexible enough
    for a facial arrangement.)

  Chelate rings are found from paths in the ligand graph that pass through
  neither the central atom nor another donor atom. The rule is not applied if
  the two arms share an atom, that is if the ligand branches next to B (for
  example the bis(2-pyridyl)methylamine unit of N4Py): such donors can only be
  facial. If the rule would put one donor trans to two different donors, the
  demand with the more rigid arms (smaller *i* + *j*) is kept, and none if
  they are equal: together they would leave no stereomer. The result does not
  depend on the order of the atoms in the SMILES.
- **Trans-cycle rule** (``minTransCycle``). Two neighbouring donor atoms of a
  chelate are not placed trans to each other, unless their chelate ring has at
  least ``minTransCycle`` atoms (the central atom is counted).
- **η³-allyl.** The central carbon is (a) the coordinating atom bonded to both
  other coordinating atoms; (b) otherwise the only coordinating atom that has
  exactly one further neighbour, if the two others have exactly two. A ligand
  for which neither holds is refused with an error.
- **η² ligands.** An H–H pair is treated as σ-H\ :sub:`2`, a C–C pair as an
  alkene or alkyne. Any other pair is refused with an error, because no
  geometry model exists for it.

Behaviour profiles
------------------

``mace.Complex.profile`` selects the set of rules:

- ``"default"``: everything on this page.
- ``"legacy_v06"``: the behaviour of version 0.6 (which existed in the repository
  only, between the released 0.5.0 and 1.0) for the following points, to regenerate structures
  made with that version:

  - conformers of a complex with a haptic ligand are not checked (rules 2–4
    of the acceptance list are skipped for them);
  - a minimization that did not converge does not reject a conformer;
  - chelate rings for the meridional rule are taken from RDKit ring
    perception only; rings that RDKit does not report (several rigid aromatic
    pincers such as terpyridine) are missed, and facial isomers are returned;
  - the central carbon of an allyl is the coordinating atom with the fewest
    hydrogens;
  - any η² pair other than H–H gets the alkene model;
  - ``rmsThresh`` compares conformers atom by atom in the order of their numbers, so
    duplicates that differ by exchanged equal atoms are kept.

The profile covers these points and the ones marked with ``legacy_v06`` above. It
does not restore the search of chelate rings for the trans-cycle rule, for which
all versions since 0.6 use the ligand graph.

Set the profile on the class (``mace.Complex.profile = "legacy_v06"``) or on
one object; stereomers inherit the profile of the complex they are generated
from.
