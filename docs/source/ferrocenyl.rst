.. _ferrocenyl link:

Ferrocenyl ligands and planar chirality
=======================================

A ferrocene unit can be a part of a ligand, as in dppf, Josiphos or Walphos. Its
iron atom is then not the central atom of the complex: it has no position number and
does not take part in the search for stereomers of the centre. The same holds for the
other metallocenes with two C\ :sub:`5` or C\ :sub:`6` rings, for example ruthenocene
and cobaltocenium. If the metal of the metallocene is itself the central atom, use the
``SAN`` geometry (:doc:`haptic_ligands`).


SMILES
------

**epic-mace** recognises the unit in all common notations. The shortest one has one
dative bond from each ring to the metal:

.. code-block:: python

    import mace

    dppf = ('c1ccccc1[P:1](c1ccccc1)[C-]1(->[Fe+2]<-[C-]2([P:2](c3ccccc3)c3ccccc3)C=CC=C2)'
            'C=CC=C1')
    X = mace.ComplexFromLigands([dppf, '[Cl-:3]', '[Cl-:4]'], '[Pd+2]', 'SP')
    X.AddConformers(10)

These are accepted too:

- bonds from the metal to all ring atoms, ordinary or dative, with the rings written
  as aromatic, with double bonds, or with single bonds only;
- one or several ordinary bonds to each C\ :sub:`5` ring;
- separate ions, ``[CH-]1C=CC=C1.[CH-]1C=CC=C1.[Fe+2]``, or radicals, if the SMILES has
  one such metal atom.

Units with a C\ :sub:`6` ring are recognised only if the metal is bonded to all ring
atoms. A ring atom can be a donor atom of the ligand, as in cyclopalladated
ferrocenes: write it as an anion without hydrogen, ``[C-:2]``.

Internally, and in the SMILES that **epic-mace** writes, the metal has a single bond to
each of the ring atoms, and all these atoms are neutral. The total charge does not change.

Not supported, and refused with a message:

- indenyl and other rings fused with an aromatic ring;
- rings bonded to each other or bridged by one or two atoms (*ansa*-metallocenes),
  because their rings are not parallel;
- metals with other ligands besides the two rings, such as Cr(CO)\ :sub:`3` on a
  phenyl ring;
- complexes with two central atoms.

Rings with heteroatoms (phospholyl) are not recognised. A bond between the metal of the
unit and the central atom, as in some dppf complexes, cannot be described: the two metals
are kept at least 3.1 Å apart.


Geometry
--------

The unit is placed as a template: two flat, parallel, regular rings at a fixed distance
from the metal. The angle of rotation between the rings is free, since the bite angle of
1,1'-diphosphines depends on it. The force field keeps the shape of the template.

============  ====================================
Metal         Distance to the plane of a ring (Å)
============  ====================================
Fe            1.65
Co            1.63
Ru, Os        1.82
other metals  from the covalent radii, as in :doc:`haptic_ligands`
============  ====================================

The values are in ``SandwichDist`` in ``mace/_parameters.py``. They are typical for the
low-spin metallocenes; in a crystal structure of a 1,1',2-substituted ferrocenyl
diphosphine complex of PtCl\ :sub:`2` the distances are 1.640 and 1.651 Å [1]_.

.. warning::

    Do not optimize ferrocenyl complexes with GFN2-xTB. It bends the ferrocene unit:
    in (dppf)PdCl\ :sub:`2` the angle between the two rings at iron becomes 148° instead
    of about 180°, and it also bends the unit when it starts from the crystal structure
    of [1]_. GFN1-xTB keeps the unit intact in both cases.


Planar chirality
----------------

A ring with two different substituents, as in Josiphos, is chiral: the metal can be on
either of its two faces. If the face is not specified,
:meth:`mace.Complex.GetStereomers` returns both, combined with the stereocentres of the
ligand:

.. code-block:: python

    josiphos = ('c1ccccc1[P:1](c1ccccc1)[C-]1(->[Fe+2]<-[CH-]2C=CC=C2)C=CC=C1'
                'C(C)[P:2](C1CCCCC1)C1CCCCC1')
    X = mace.ComplexFromLigands([josiphos, '[Cl-:3]', '[Cl-:4]'], '[Pd+2]', 'SP')
    for Y in X.GetStereomers(dropEnantiomers = False):
        print(Y.GetIUPACDescriptor()['text'], mace.MolToSmiles(Y.mol))

The four stereomers have the labels ``S,Rp``, ``S,Sp``, ``R,Rp`` and ``R,Sp``, with the
numbers of the atoms. To specify the face, give a chiral mark to one ring atom that is
bonded to the metal, ``[C@-]1(->[Fe+2]...)`` or ``[C@@-]1(->[Fe+2]...)``, and check
the label. The face is kept in all generated structures and in xyz-files, and each
conformer is checked for it. For a structure read from a file, ``verified`` of
:meth:`mace.Complex.GetIUPACDescriptor` is False if its coordinates have the other face.

.. note::

    If the face is not specified and conformers are generated without
    :meth:`mace.Complex.GetStereomers`, they can have either face, as for a
    stereocentre without a mark.

**Rp** and **Sp** follow the rule of Schlögl that is common for ferrocenes: look at the
ring from the side opposite to the metal; if the shorter way around the ring from the
substituent of the highest CIP priority to the next one is clockwise, the label is
Rp. The label belongs to the ring atom with the first of these substituents. Some
papers and programs treat each ring atom as a tetrahedral stereocentre instead; their
symbols can differ from these for the same structure. The priorities are those of
the substituents in the complex, where a donor atom is also bonded to the central atom.
In rare cases, when two substituents differ only beyond a donor atom, the label can
therefore differ from that of the free ligand. The rule was checked against a crystal
structure of an (*R*,\ *R*\ :sub:`Fc`)-Walphos complex [2]_: for the coordinates of its
substituted ring and iron atom, **epic-mace** gives ``Rp``.


.. [1] *Acta Cryst.* **2008**, E64, `doi:10.1107/S1600536807065105 <https://doi.org/10.1107/S1600536807065105>`_.
.. [2] *Acta Cryst.* **2011**, E67, `doi:10.1107/S1600536811036506 <https://doi.org/10.1107/S1600536811036506>`_.
