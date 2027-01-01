.. _trex link:

Exchange with T-REX
===================

.. note::

    This feature needs the optional package ``trex``.

T-REX is a line notation for transition metal complexes introduced by
Kevlishvili and Dorabawila [1]_ and implemented in the package ``trex`` [2]_.
A T-REX string lists the central atom with its oxidation state, the free
ligands as SMILES, the donor atoms that are trans to each other, and a
chirality flag:

.. code-block:: text

    Co{+3} | L=[ SMILES:NCCN, SMILES:NCCN, SMILES:[Cl-], SMILES:[Cl-] ] | MAP:{ (1:1, 2:1), (1:4, 3:1), (2:4, 4:1) } | G:O | X:Λ

EPiC-MACE exports every stereomer to this notation, so that the structures
can be passed to other tools. The string is built, canonicalized and parsed
by the ``trex`` package itself, and the chirality flag is computed by its
function ``trex.chirality.compute_chirality`` from the positions of the donor
atoms in the polyhedron. Nothing of EPiC-MACE is added to the string: the
family code, the atom numbering and the IUPAC descriptors stay in the other
fields of the output.

The notation and the ``trex`` package are the work of their authors; please
cite [1]_ when you use the strings.


Installation
------------

The ``trex`` package needs Python 3.9 or newer. It pins one RDKit release,
therefore install it without its dependencies, at the revision the adapter
was written for and tested with:

.. code-block:: bash

    pip install "pydantic>=2" networkx typer ruamel.yaml
    pip install --no-deps "git+https://github.com/KevlishviliGroup/trex@66dc90d38406790df75b2a11d0d6ffb6ae5b5802"

Without the package everything else works as before, and the T-REX fields
have the status "unavailable".


Usage
-----

.. code-block:: python

    >>> import mace
    >>> X = mace.ComplexFromLigands(['[NH3:1]', '[NH3:1]', '[Cl-:1]', '[Cl-:1]'], '[Pt+2]', 'SP')
    >>> for Y in X.GetStereomers(regime = 'CA'):
    ...     D = Y.GetTREX()
    ...     print(Y.GetIUPACDescriptor()['descriptor'], D['trex_status'], D['trex_string'])
    SP-4-2 verified Pt{+2} | L=[ SMILES:[Cl-], SMILES:[Cl-], SMILES:N, SMILES:N ] | MAP:{ (1:1, 3:1), (2:1, 4:1) }
    SP-4-1 verified Pt{+2} | L=[ SMILES:[Cl-], SMILES:[Cl-], SMILES:N, SMILES:N ] | MAP:{ (1:1, 2:1), (3:1, 4:1) }

:meth:`mace.Complex.GetTREX` returns the string (``trex_string``), its status
and the reason of the status, the chirality flag, the oxidation state of the
header, the atoms whose configuration is not kept (``lost_centres``, numbers
of the atoms in the output), the reference, the tested revision of the
package and the installed one.

The command-line tool writes the columns ``trex``, ``trex_status`` and
``trex_reason`` to ``<name>_isomers.csv`` and the column ``trex`` to
``<name>_conformers.csv``. The comment line of xyz-files has the key
``trex`` (string, status, reason, version and revision of the package), and
the records of :class:`mace.StereomerSearch` have the keys ``trex``,
``trex_status`` and ``trex_reason``. For example,

.. code-block:: bash

    mkdir -p out
    epic-mace out --name CoCl2en2 --geom OH --CA "[Co+3]" \
        --ligands "[NH2:1]CC[NH2:1]" "[NH2:1]CC[NH2:1]" "[Cl-:1]" "[Cl-:1]" \
        --regime CA --num-confs 2 --get-enantiomers

gives in ``CoCl2en2_isomers.csv`` (other columns are omitted):

.. code-block:: text

    iso  iupac             trex                                                                trex_status
    0    OC-6-2'2-A Delta  Co{+3} | L=[ ... ] | MAP:{ (1:1, 2:1), (1:4, 3:1), (2:4, 4:1) } | G:O | X:Λ  verified
    1    OC-6-2'2-C Lambda Co{+3} | L=[ ... ] | MAP:{ (1:1, 2:1), (1:4, 3:1), (2:4, 4:1) } | G:O | X:Δ  verified
    2    OC-6-12'          Co{+3} | L=[ ... ] | MAP:{ (1:1, 2:1), (1:4, 2:4), (3:1, 4:1) } | G:O        verified


How a string is checked
-----------------------

A string that looks stable is not yet a proof that nothing was lost. Each
exported string is therefore put through a round trip:

1. the complex is cut into the free ligands, and the trans pairs and single
   positions of its polyhedron are written with the numbers of the donor
   atoms in the ligand SMILES;

2. the ``trex`` package canonicalizes this description, and computes the
   chirality flag from the ideal positions of the donor atoms;

3. the canonical string is canonicalized once more and must not change;

4. the canonical string is parsed, and the complexes it stands for are
   rebuilt: the donor atoms are put on the polyhedron so that the trans
   pairs are trans, in the two mirror-image ways, and those ways are kept
   for which the ``trex`` package computes the chirality flag of the string.
   The meaning of ``@``, ``@@``, ``Δ`` and ``Λ`` is thus always taken from
   the package and never from a table;

5. the rebuilt complexes are compared with the original one by
   :meth:`mace.Complex.IsEqual`, i.e. central atom and its charge, ligands
   with their stereocentres, donor atoms, trans relations, polyhedron and
   handedness, under all rotations of the polyhedron and all permutations
   of equivalent ligands.

The status tells the result:

- **verified**: the string is canonical, and it describes this stereomer and
  no other one;

- **partial**: the string is valid, but more than one stereomer has it. The
  reason says what is lost (see below). Never merge structures because their
  partial strings are equal;

- **unsupported**: nothing is exported (``trex_string`` is ``None``): haptic
  ligands, vacant positions, undefined positions of the donor atoms, or the
  canonical string turned out to describe another stereomer;

- **unavailable**: the package ``trex`` is not installed.

The donor atoms of a symmetric ligand can be numbered in several equivalent
ways (which of the two nitrogen atoms of ethylenediamine is atom 1), and the
canonical string of the tested revision of ``trex`` sometimes depends on this
choice. EPiC-MACE lets the package canonicalize all equivalent choices and
takes the first string in the alphabetical order that passes the round trip.
With this the string of a stereomer does not depend on the order of atoms and
ligands in the input or on the orientation of the polyhedron. Another program
that writes the same complex with another numbering can still get another
valid string from the ``trex`` package.


What the strings do not keep
----------------------------

These are properties of the notation or of the tested revision of the
package, they are found by the round trip and reported in ``trex_reason``.

**Stereocentres that exist only in the complex.** The ligands of a T-REX
string are free ligands. A secondary amine or a thioether that becomes a stereocentre on
coordination has no configuration in the free ligand, so it cannot be
written. Example: the pincer complex [RuH\ :sub:`2`\ (PPh\ :sub:`3`\ )(SNS)]
with SNS = MeS(CH\ :sub:`2`)\ :sub:`2`\ NH(CH\ :sub:`2`)\ :sub:`2`\ SMe has
36 stereomers (both enantiomers of the chiral ones counted), which give five different strings; all 36 are "partial",
and ``lost_centres`` gives the nitrogen and sulfur atoms, whose configurations are lost. The five arrangements of the
donor atoms alone (regime "CA") are "verified". Stereocentres that exist in
the free ligand (carbon atoms, phosphorus donor atoms of phosphanes) are kept.

**Tris(bidentate) complexes.** For three chelate rings at the ideal positions
of the octahedron ``compute_chirality`` returns no flag, so both enantiomers
of [Co(en)\ :sub:`3`]\ :sup:`3+` have one string (status "partial", "the
string ... describes both enantiomers"). The IUPAC descriptor distinguishes
them.

**The letters Δ and Λ.** For cis-bis(bidentate) complexes the package assigns
``Δ`` or ``Λ``. In the tested revision the letter depends on which of two
equivalent donor atoms of a chelate has the lower number in the MAP block, so
it marks the enantiomer only together with the canonical string, and it can
differ from the skew-line symbol of the IUPAC descriptor (in the example above
the stereomer *OC*-6-2'2-*A*, Δ by IR-9.3.4.11, has ``X:Λ``). Both enantiomers
are still told apart, and each string is verified by the round trip.

**Ligands with a symmetric backbone.** For some arrangements of linear
tetradentate and macrocyclic ligands the canonicalization renames equivalent
donor atoms independently and returns the MAP block of another stereomer.
Such a string is not given out (status "unsupported", the reason contains the
string that was rejected).

**Oxidation state.** The header takes the formal charge of the central atom
of the SMILES of the complex. It is the oxidation state as long as the
ligands are written with their charges, which the dative-bond SMILES of
EPiC-MACE require; it is not checked independently. The spin state is not
known to EPiC-MACE and is not written.


What was tested
---------------

The adapter was tested with the revision
``66dc90d38406790df75b2a11d0d6ffb6ae5b5802`` of the ``trex`` package on RDKit
2026.09 (the package itself pins RDKit 2025.3.5). The tests
(``tests/test_trex.py``) cover square-planar, octahedral, tetrahedral,
trigonal-bipyramidal and square-pyramidal centres with monodentate ligands,
octahedra with chelate ligands, stereocentres of ligands, isotopes and
hydrides, inputs written in different ways, enantiomers and diastereomers,
and the cases of the previous section. Haptic ligands are not exported,
although the notation has a syntax for them. Reading a T-REX string that
was written by another program into EPiC-MACE is not a public function yet.

.. [1] A. Kevlishvili, D. Dorabawila, *Digital Discovery*, **2026**, *5*,
       2845–2860, DOI: `10.1039/D6DD00129G <https://doi.org/10.1039/D6DD00129G>`_.

.. [2] https://github.com/KevlishviliGroup/trex (MIT license).
