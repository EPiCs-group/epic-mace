Changelog
=========

1.0.0rc1
--------

Changes since version 0.5.0, the last one released on PyPI. Version 0.6.0 existed
in the repository only; its changes are included here, and
``Complex.profile = "legacy_v06"`` and ``Complex.numbering = "legacy"`` reproduce
parts of its behaviour.

New features
~~~~~~~~~~~~

- **Current RDKit and Python.** The restriction to RDKit 2020.09 and Python 3.7
  is removed; see `RDKit versions`_ for what had to change.

- **Haptic and σ ligands** (:doc:`haptic_ligands`): σ-H\ :sub:`2`, alkene,
  alkyne, allyl, diene, Cp and arene ligands, written with a centroid dummy
  atom ``[*:N]``.

- **Ferrocenyl ligands** (:doc:`ferrocenyl`) such as dppf, Josiphos and Walphos: a
  metallocene unit inside a ligand is recognised in all common notations and built from a
  template, and planar chirality is part of the stereomer search, with the labels Rp
  and Sp.

- **More geometries**: tetrahedral (``TET``), square-pyramidal (``SPY``),
  trigonal-bipyramidal (``TBP``) and sandwich (``SAN``).

- **Exhaustive stereomer search** (:doc:`exhaustive_search`):
  :meth:`mace.Complex.FindStereomers` and ``--exhaustive`` try to generate 3D
  structures for all stereomers and report the outcome of each. With
  ``GetStereomers(rules = 'label')`` the empirical rules only label the
  stereomers.

- **Reproducible atom numbering and family codes** (:doc:`numbering`): the atoms
  of the core have the same numbers for all stereomers and substituents, and
  each stereomer has a canonical code. New: :class:`mace.Template`,
  :meth:`mace.Complex.GetNumbering`, :meth:`mace.Complex.GetOutputAtoms`,
  :meth:`mace.Complex.GetFamilyCode`, :meth:`mace.Complex.GetStereoInfo`.

- **Description of the coordination sphere**: :meth:`mace.Complex.GetCoordination`
  returns the donor atoms, haptic groups and ligands with their atom numbers.

- **Time limit** for the generation of a conformer: the attribute ``maxEmbedTime``
  and the option ``--max-embed-time``.

- **Generation on several CPU cores**: ``epic-mace`` and the GUI use all cores by default,
  ``--cores`` limits their number. The structures do not depend on it.

- **IUPAC stereodescriptors** (:doc:`iupac`) of square-planar, octahedral,
  tetrahedral, trigonal-bipyramidal and square-pyramidal centres by the IUPAC
  Recommendations 2005: :meth:`mace.Complex.GetIUPACDescriptor`,
  ``--iupac-suffix``.

- **Export to the T-REX line notation** (:doc:`trex`) with the optional package
  ``trex``: :meth:`mace.Complex.GetTREX`.

- **Graphical interface** (:doc:`gui`): ``epic-mace-gui`` starts a local web
  application with the functions of the command-line tool and a 3D view. It
  reads drawings (MOL, CDXML) and exchanges structures with ChemDraft.

- **Geometry optimization with the UMA potential** (:doc:`gui`), with checks
  that no donor atom was lost, that the IUPAC descriptor is the same, and of the
  shape of the coordination polyhedron.

- **Campaigns in a database** (:doc:`database`): ``epic-mace --db campaign.db`` adds
  the structures to an ASE database instead of writing xyz-files and tables. The new
  command ``epic-mace-db`` optimizes them with UMA or GFN2-xTB (``optimize``: resumable, several
  jobs can share the work), searches for more conformers with CREST and GFN2-xTB (``crest``),
  selects different ones for DFT (``filter``), adds existing xyz-files (``import``), writes
  xyz-files and tables (``export``) and prints an overview (``status``).

- **Comparison of structures** (:doc:`explorer`): ``epic-mace-gui campaign.db`` shows the
  energies of all stereomers and conformers of a database and compares up to four
  structures: superposition, RMSD, coordination geometry and relative energies. Stereomers that
  differ only in the direction of an N-H group have a label such as "NH syn to Cl".

- **Coordinated thioethers and selenoethers are stereocentres.** The stereomer search now finds
  both configurations of a coordinated R-S-R' or R-Se-R' donor atom, and a conformer keeps the
  configuration of its stereomer. Before, the configuration was left to chance. Complexes
  with such ligands have more stereomers now: 42 instead of 12 for
  RuHCl(CO)(EtSCH\ :sub:`2`\ CH\ :sub:`2`\ NHCH\ :sub:`2`\ CH\ :sub:`2`\ SEt).

- **Tables of the results**: the command-line tool writes
  ``<name>_isomers.csv`` and ``<name>_conformers.csv``.

- The page :doc:`parameters` lists the numerical parameters and rules that
  affect the results.

- Isotopes of donor atoms (``[15NH3:1]``, ``[2H-:1]``) are kept.

- Complexes can be copied (``copy.deepcopy``) and pickled with their conformers.

Changes of behaviour
~~~~~~~~~~~~~~~~~~~~

3D generation:

- The command-line tool and the GUI give each conformer its own random seed, which is defined
  by the stereomer. The result for a complex no longer depends on the other complexes of
  the run. The conformers differ from those of earlier versions.

Stereomer search:

- Stereomers are sorted by their family codes, and of two enantiomers the one
  with the smaller code is kept. Before, both depended on the way the SMILES was
  written. Atoms of xyz-files are written in the order of the template. The
  numbers of isomers in file names and of atoms in files therefore differ from
  those of 0.5.0; ``Complex.numbering = 'legacy'`` or ``--numbering legacy``
  restores the previous order.

- **Trans-cycle rule**: chelate rings are found from the graph of the ligand.
  RDKit ring perception, used before, missed the rings of some polydentate
  ligands, so that impossible arrangements were returned. For example, the
  search of ``examples/04_stereomers_CA`` returns two instead of three
  stereomers; the third one is strained by about 800 kcal/mol.

- **Meridional rule**: also uses the ligand graph, so it is now applied to rigid
  pincers such as terpyridine that were missed. It is no longer applied to three
  donors whose chelate arms share an atom (tripodal ligands such as N4Py and
  clathrochelates), which got no stereomers before, or to arms with three single
  bonds. Contradicting demands are resolved in a way that does not depend on the
  order of atoms.

- If the rules would remove every stereomer,
  :meth:`mace.Complex.GetStereomers` returns all of them with a warning instead
  of an empty list.

3D generation:

- Conformers are rejected if the minimization did not converge, if a donor atom
  is too far from or too close to the metal, or if two atoms are much too close.

- Coordinates and energies for a given random seed differ from those of 0.5.0,
  because the distance bounds and restraints have changed.

- The distance between the metal and an η\ :sup:`5` or η\ :sup:`6` ring follows from the
  covalent radius of the metal (:doc:`haptic_ligands`), and the force field holds it.
  The target was 1.9 Å (Cp) or 1.75 Å (arene) for all metals, and other ligands pushed the
  ring further away: ferrocene had 2.0 Å, now 1.72 Å (experiment: about 1.65 Å).

- :meth:`mace.Complex.AddConstrainedConformer` aligns the complex to the
  requested conformer of the core (it used the first one), and a failed call does
  not leave the complex in an inconsistent state.

- :meth:`mace.Complex.GetRepresentativeConfs` with ``dropCloseEnergy = True``
  compares conformers in the order of their energies; before, it could drop the
  conformer of the lowest energy. It returns an empty list for a complex without
  conformers.

- **Duplicate conformers are removed.** The threshold ``rmsThresh`` (``--rms-thresh``)
  compared atoms by their numbers, so most duplicates of complexes with equal
  substituents or ligands were kept: 68 of 96 conformers of the stereomers of
  RuHCl(CO)(PNP) with methyl groups on P were within 0.1 Å of another one. Now equal
  atoms can be exchanged, hydrogens on carbon are ignored, the mirror image of an achiral complex is
  the same conformer, and the conformer with the lower energy is kept. The default of
  the command-line tool and the graphical interface is 0.1 Å (0 and 0.5 Å before). The same
  threshold removes more conformers than before: use about 0.5 instead of 1.0.

- Energies are in kcal/mol. The help and the documentation said kJ/mol; the
  labels are corrected, not the values.

Input and errors:

- Input that cannot be processed gives an error message: atoms that are not
  bonded to the metal, donor labels outside of the range of the geometry,
  unreadable SMILES, η² ligands other than H–H and C–C, wrong substituents.
  :func:`mace.MolFromSmiles` raises ``ValueError``.

- The command-line tool prints input errors to stderr and returns the exit
  status 1. It refuses ``--complex`` together with ``--ligands`` or ``--CA``, and
  combinations of substituents that would get the same file name.

- ``epic-mace-quickstart`` does not overwrite existing files unless ``--force``
  is given.

- :meth:`mace.Complex.IsEqual` and :meth:`mace.Complex.IsEnantiomer` return
  ``False`` for complexes of different geometry.

Corrections
~~~~~~~~~~~

- :func:`mace.AddSubsToMol` keeps the E/Z configuration of a double bond next to
  the attachment point, and :func:`mace.ComplexFromMol`,
  :func:`mace.ComplexFromLigands` and :func:`mace.AddSubsToMol` do not change the
  molecules that are passed to them.

- :meth:`mace.Complex.GetBondedLigand` keeps the configuration of the donor atoms.

- ``--res-structs`` is used in the stereomer search, and substituents can be
  combined with ``--regime ligands``.

- An arene ring written with one bond to the centroid (``[*:1]c1ccccc1``) keeps the
  hydrogen of this carbon atom in the output. Xyz-files of such complexes had one
  hydrogen too few per ring; calculations that were started from them have a wrong
  composition and electron count.

- The hydrogen that is added to a Cp or arene ring does not collide with other atoms.

- :meth:`mace.Complex.AddConstrainedConformer` works for sandwich complexes with both
  engines (RDKit 2023.09 and later), and rejects conformers in which a part of the core
  is mirrored.

- Five-coordinate complexes of Fe, Ru, Os, Mn and other metals do not stop with
  the RDKit error ``bad params pointer``.

RDKit versions
~~~~~~~~~~~~~~

Version 0.5.0 gives wrong results with RDKit newer than 2020.09. The causes, and
what is done about them now:

- Since RDKit 2022.03 a dative bond is not counted as a neighbour in stereo
  perception. A donor atom whose fourth neighbour is the metal, for example the
  NH group of a coordinated amine, lost its chirality, and the search with
  ``regime = "all"`` or ``"ligands"`` returned too few stereomers (one instead of
  six for a cyclam-type ligand). Stereochemistry is now perceived on a copy of
  the molecule with single instead of dative bonds.

- The distance bounds that RDKit generates for atoms on different sides of the
  metal depend on its version and can contradict the geometry template. With
  recent versions, small complexes such as Cr(CO)\ :sub:`6` could not be embedded
  at all. The upper bounds are now derived from the template only, and the lower
  bounds are kept where they agree with it.

- Most attempts of distance geometry gave the mirror image of the requested
  arrangement, or a distorted one. The metal and the donor atoms are now fixed at
  the positions of the template during embedding (RDKit 2023.09 and later), and a
  mirror image is reflected if the complex has no tetrahedral stereocentres.

- RDKit changed the energy of UFF angle restraints between versions 2020.09 and
  2021.09, by a factor of about 6,500 for the same force constant. The angles at
  the metal were practically frozen, and the energies contained thousands of
  kcal/mol of restraint penalties. The force constants are now converted to the
  convention of the installed version.

With these changes, the stereomer search gave the same stereomers with RDKit
2020.09.5 and 2026.09.3 for a sample of 380 complexes of CSD ligands, and 3D
structures were generated for all of the 312 stereomers tested with each version.

Energies of one structure can still differ between RDKit versions, for example
for Fe(acac)\ :sub:`3` and Fe(CO)\ :sub:`5`, because the UFF atom types of RDKit
differ. Compare energies only between conformers of one complex that were
generated with one version of RDKit.

Known limitations
~~~~~~~~~~~~~~~~~

- The check of conformers is a broad test of the geometry, not a model of the
  bonds of each metal. Optimize the structures with a quantum-chemical method.
- The distances of η\ :sup:`2` to η\ :sup:`4` ligands do not depend on the metal.
- CIP rules 3–5 are not implemented; descriptors that need them have the status
  "unresolved".


0.5.0
-----

The first tracked version. The main features are:
  
  - The :class:`mace.Complex` class describing mononuclear octahedral and square-planar metal complexes:
  
    - the :meth:`mace.Complex.GetStereomers` method for stereomer search;
    
    - :meth:`mace.Complex.AddConformers` and :meth:`mace.Complex.AddConstrainedConformers` methods for generation of 3D atomic coordinates;
    
    - the :meth:`mace.Complex.GetRepresentativeConfs` method for filtering representative set of conformers;
    
    - the :meth:`mace.Complex.GetBondedLigand` method extracting geometry of coordinated ligand (to use in molSimplify).
  
  - The :func:`mace.ComplexFromXYZFile` function reading complex from the **epic-mace**-generated xyz-file.
  
  - The :func:`mace.AddSubsToMol` function functionalizing ligands and complexes by adding substituents.
  
  - Command-line interface:
    
    - **epic-mace**: supports all main features of the **mace** package;
    
    - **epic-mace-quickstart**: generates templates for the input and substituents files.


