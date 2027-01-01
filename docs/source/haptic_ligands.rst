.. _haptic link:

Haptic and sigma complexes
==========================

**epic-mace** supports η²–η⁶ haptic ligands (pi-complexes) and σ-bound
two-electron donors such as σ-H₂ (Kubas-type) complexes. They are encoded
using a **centroid dummy atom** in SMILES. The centroid takes one position of the
coordination polyhedron, so haptic ligands can be combined with every geometry:
octahedral (``OH``), square-planar (``SP``), tetrahedral (``TET``, also for
half-sandwich complexes), sandwich (``SAN``) and the others.
As for any other ligand, every bond to the metal is written as a dative bond
(``<-``), and charges are written explicitly.


Background
----------

Classical ligands in **epic-mace** donate through a single atom (N, O, P, C,
etc.). Haptic ligands such as η⁵-cyclopentadienyl or η²-ethylene coordinate
through a *face* or *bond* of the ligand, not a single atom. **epic-mace**
handles this via a phantom **centroid atom**: a dummy atom (``*``) with a map
number placed at the geometric centre of the coordinating fragment. The dummy
occupies one coordination position just like any other donor atom; the actual
π-system atoms are attached to it as ordinary bonds.

.. code-block:: text

    Metal ← [*:N](haptic-atom₁)(haptic-atom₂)...
             ↑ centroid (dummy, map number N)

The force field treats the centroid as the donor atom:

- the **M–centroid distance** is calculated from the radius of the metal for η⁵ and
  η⁶ rings, and tabulated in ``HapticDist`` for the other hapticities;
- the **centroid–ring-atom distances** are constrained via ``HapticCentR``
  (geometric radius of the coordinating fragment), keeping the ligand correctly
  positioned during MM optimisation.

No hybridisation-based angle constraints are applied to centroid atoms, since
the ring or bond geometry is fully described by the centroid–atom distance
constraints.


SMILES encoding
---------------

The centroid atom is written as ``[*:N]`` where ``N`` is the coordination
position (1–6 for ``OH``, 1–4 for ``SP`` and ``TET``). The dative bond goes **from the
centroid to the metal**, just like any other donor atom. The haptic atoms are
attached to the centroid with ordinary single bonds.

General pattern::

    [Metal](<-[other-ligands...])<-[*:N](haptic-atom₁)(haptic-atom₂)...

The hapticity η is usually determined automatically by counting the non-metal
neighbours of the centroid atom. For Cp/Cp*/arene-style ligands, a centroid
bonded to a single ring carbon is automatically expanded to the full 5- or
6-membered pi ring internally.


Examples
--------

σ-H₂ (Kubas complex, η²)
~~~~~~~~~~~~~~~~~~~~~~~~~

A W(0) Kubas-type complex with five CO/PR₃ ligands and one coordinated H₂
molecule. The H₂ centroid occupies position 6:

.. code-block:: python

    from mace import Complex

    smiles = "[W](<-[C-:1]#[O+])(<-[C-:2]#[O+])(<-[C-:3]#[O+])(<-[PH3:4])(<-[PH3:5])<-[*:6]([H])[H]"
    c = Complex(smiles, "OH")
    c.AddConformer()

The two H atoms are attached to the centroid; the force field pins the
centroid 1.85 Å from W and each H atom 0.55 Å from the centroid (an H–H
distance of 1.10 Å; it is 0.74 Å in free H₂ and roughly 0.8–1.0 Å in Kubas
complexes, so optimize the structure before using it).

η²-alkene (Zeise's salt type, SP)
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

Square-planar Pt(II) complex with one η²-ethylene ligand:

.. code-block:: python

    smiles = "[Pt+2](<-[Cl-:1])(<-[Cl-:2])(<-[Cl-:3])<-[*:4]([CH2])[CH2]"
    c = Complex(smiles, "SP")
    c.AddConformer()

η³-allyl
~~~~~~~~~

.. code-block:: python

    smiles = "[Pd+2](<-[Cl-:1])(<-[Cl-:2])<-[*:3]([CH2])([CH])[CH2]"
    c = Complex(smiles, "SP")
    c.AddConformer()

All three allyl carbons are attached to the centroid; the central carbon is
recognised from the bonds between them.

η⁵-cyclopentadienyl (piano stool, TET)
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

The piano-stool complex CpMn(CO)₃: the Cp centroid occupies one corner of a
tetrahedron and the three carbonyls the others. The centroid is bonded to
one ring carbon, and the ring is recognised automatically:

.. code-block:: python

    smiles = "[Mn+](<-[C-:2]#[O+])(<-[C-:3]#[O+])(<-[C-:4]#[O+])<-[*:1][C-]1C=CC=C1"
    c = Complex(smiles, "TET")
    c.AddConformer()

η⁶-arene (piano stool, TET)
~~~~~~~~~~~~~~~~~~~~~~~~~~~

.. code-block:: python

    smiles = "[Ru+2](<-[Cl-:2])(<-[Cl-:3])(<-[NH3:4])<-[*:1]c1ccccc1"
    c = Complex(smiles, "TET")
    c.AddConformer()


In this notation the bond to the centroid takes the place of the hydrogen atom of
the ring carbon that is bonded to it, for Cp and for arene rings. **epic-mace** adds
this hydrogen to the output, as the last atom, and keeps its place free during the
force-field optimization.


Coordinated atoms and ligands
-----------------------------

:meth:`mace.Complex.GetCoordination` tells which atoms of the output are bonded to
the metal and to which ligand they belong. A haptic ligand has one site with all its
coordinated atoms:

.. code-block:: python

    info = c.GetCoordination()
    for site in info['sites']:
        print(site['atoms'], site['hapticity'], site['centroid'], site['ligand'])


Stereomer generation
--------------------

Stereomer search works exactly as for classical complexes. The centroid dummy
atom is a regular donor atom with a map number, so all permutation and
equivalence logic is unchanged. For example:

.. code-block:: python

    from mace import ComplexFromLigands

    ligands = ["[*:1][C-]1C=CC=C1", "[C-:1]#[O+]", "[NH3:1]", "[Cl-:1]"]
    c = ComplexFromLigands(ligands, "[Ru+2]", "TET")
    stereomers = c.GetStereomers(regime="CA", dropEnantiomers=True)

This half-sandwich complex is chiral at the metal; with
``dropEnantiomers=False`` both enantiomers are returned.


Default distance parameters
-----------------------------

The tables below show the default distances used by the force field.

The distance from the metal to the centroid of an **η⁵ or η⁶ ring** depends on the
metal. The M–C distance is the sum of the covalent radii of the metal and carbon
(`Cordero et al. 2008 <https://doi.org/10.1039/b801115j>`_, low-spin values for Mn,
Fe and Co), and the distance to the centroid is the square root of
*d*\ (M–C)² – *R*\ ², with the radius *R* of the ring from the second table. This
gives, for example, 1.69 Å for Fe–Cp, 1.86 Å for Ru–Cp, 2.20 Å for Zr–Cp and 1.72 Å
for Ru–arene. High-spin complexes such as manganocene have longer distances. For
metals outside of the d- and f-block, and in the ``legacy_v06`` profile, the distance
is 1.90 Å (η⁵) or 1.75 Å (η⁶).

For the other haptic ligands the distances do not depend on the metal.

**M–centroid distance** (``HapticDist``, Å):

+-------------+-------+-----------------------------+
| Hapticity η | Value | Typical systems             |
+=============+=======+=============================+
| η²          | 1.85  | σ-H₂, alkene, alkyne        |
+-------------+-------+-----------------------------+
| η³          | 2.00  | allyl, open-ring Cp         |
+-------------+-------+-----------------------------+
| η⁴          | 2.00  | butadiene, COD fragment     |
+-------------+-------+-----------------------------+

**Centroid–haptic-atom distance** (``HapticCentR``, Å):

+-------------+-------+----------------------------------------------+
| Hapticity η | Value | Geometric basis                              |
+=============+=======+==============================================+
| η² (H₂)     | 0.55  | half of a stretched H–H bond                 |
+-------------+-------+----------------------------------------------+
| η² (C–C)    | 0.67  | half of a C=C bond                           |
+-------------+-------+----------------------------------------------+
| η³          | 1.20  | allyl half-width                             |
+-------------+-------+----------------------------------------------+
| η⁴          | 1.15  | diene half-width                             |
+-------------+-------+----------------------------------------------+
| η⁵          | 1.21  | Cp ring radius (0.851 × C–C, C–C = 1.40)     |
+-------------+-------+----------------------------------------------+
| η⁶          | 1.40  | arene ring radius (R = C–C = 1.40)           |
+-------------+-------+----------------------------------------------+

To override a default, modify the class attribute before creating the object. A
value for 5 or 6 replaces the calculated distance for all metals:

.. code-block:: python

    from mace import Complex

    # Tighten the M-centroid distance for a W(0) σ-H₂ complex
    Complex._HapticDist[2] = 1.78
    c = Complex("[W](<-[C-:1]#[O+])(<-[C-:2]#[O+])(<-[C-:3]#[O+])(<-[PH3:4])(<-[PH3:5])<-[*:6]([H])[H]", "OH")


Known limitations
-----------------

- **Distance defaults are approximations.** For quantitatively accurate
  starting geometries, always follow **epic-mace** output with a DFT
  optimisation. The MM structures are intended as reasonable starting points
  only.

- **Full sandwiches (ferrocene-type)** are supported through the ``SAN``
  geometry, with two opposed haptic centroids around the metal. For a
  ferrocene unit inside a ligand (dppf, Josiphos) see :doc:`ferrocenyl`.

- **Piano-stool complexes** [(η⁵-Cp)ML₃] are built with the ``TET`` geometry. Its
  ideal L–M–L angles are 109.5°, larger than in real three-legged piano stools
  (about 90–95°). The ``OH`` geometry with two empty positions is accepted too,
  but it can put two of the three legs trans to each other.

- **Substituents on haptic ligands** (e.g. methylated Cp) are fully supported —
  just attach them to the ring carbon atoms in the normal way.
