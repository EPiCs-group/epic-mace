When to use
===========

.. note::
    
    **Long story short**: use *epic-mace* if you need:
      
      1. to perform stereoisomeric and conformational analysis of the ligand;
      
      2. to generate possible metal complex geometries for the computations of a catalytic cycle;
      
      3. to find the dependence of the properties of the ligand or complex on the substituents.


Any computational research starts with an atomic model. There are 3 main approaches for their preparation:

  - **manual preparation** — this most traditional way has some disadvantages:
    
    1. it cannot be automated and thus cannot be used in high-throughput computational pipelines;
    
    2. the quality of the structure can greatly depend on the experience of the computational chemist introducing an additional bias into results. However, that problem can be overcome by using conformational sampling techniques.
  
  - **use experimental geometries** — the shortcomings of this approach overlap significantly with manual generation:
    
    1. not all molecular systems have experimental geometries (mainly XRD, NMR for biomolecules);
    
    2. using the experimental geometry without additional conformational sampling may lead to inadequate results, especially in catalysis where kinetics, not thermodynamics, plays a decisive role.
  
  - **automated 3D generation** — the ideal option if the software does not have significant flaws.


The rapid development of chemoinformatics over the past twenty years has given us many tools for the automatic generation of atomic models of a wide range of chemical systems, including small molecules, biomolecules, and some inorganic systems (like crystal surfaces, amorphous solids, etc.). However, support for metal complexes has appeared only in recent years:

  1. `molSimplify`_ has an excellent library of ligands and tools for generating metal complexes of various molecular geometries (in addition to a wide range of other features). However, it does not enumerate all stereomers, which can be crucial for catalysis. In addition, it often fails to generate atomic coordinates for ligands with a denticity of three or more (unless their geometry in the coordinated state was pre-generated).

  2. `RDKit`_ can store octahedral, square-planar, and trigonal-bipyramidal stereochemistry since version 2022.09. However, it does not offer a stereomer search for metal complexes with polydentate ligands, or reliable 3D coordinates for them.


And here comes **epic-mace**! Its main function is to generate the possible stereomers of mononuclear complexes, above all square-planar and octahedral ones, which are the most common systems in homogeneous catalysis. Therefore, if you need:

  1. to perform stereoisomeric and conformational analysis of the ligand;
  
  2. to generate possible metal complex geometries for the computations of a catalytic cycle;
  
  3. to find the dependence of the properties of the ligand or complex on the substituents,

then **epic-mace** is made to generate initial geometries for further computations and molecular modeling.


.. _molSimplify: https://molsimplify.mit.edu/
.. _RDKit: https://www.rdkit.org/docs/RDKit_Book.html#octahedral


