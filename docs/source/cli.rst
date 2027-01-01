Command line interface
======================

.. note::
    Before you start reading this section, we recommend looking through the package :ref:`cookbook <cookbook link>` to get a better understanding of the **epic-mace**'s features. This should not be a problem even if you have no programming experience, just concentrate on the input and output data.


There are two ways to specify the task for **epic-mace**: via an input file or via command line arguments. Since they can easily be transformed into each other, we will start by describing syntax of input files as a more convenient and reproducible method.

.. warning::
    Do not forget to activate the environment with the installed **epic-mace** package before using it!


Preparing input
---------------

To avoid the inconvenience of creating input files from scratch, one can use **epic-mace-quickstart** command, which creates templates of the input file **mace_input.yaml** and the substituents' file **substituents.yaml** in the working directory:

.. code-block:: bash

    epic-mace-quickstart

If you want to create these files in another directory, specify the corresponding path as the first argument:

.. code-block:: bash

    mkdir subdir
    epic-mace-quickstart subdir

Existing files are not overwritten, unless the option ``--force`` is given.

To launch **epic-mace** with the given input file, use the following command:

.. code-block:: bash
    
    epic-mace --input mace_input.yaml


Syntax of input file
--------------------

**epic-mace**'s input file is a `YAML`_-formatted text file, containing key-value pairs for the command line tool's arguments. They can be provided in any order, however, it is more convenient to divide them into six groups:
  
  1. Output
  2. Structure
  3. Stereomer search
  4. Conformer generation
  5. Filtering conformers
  6. Substituents


Output
^^^^^^

Path to an output directory:

.. code-block:: yaml
    
    # output directory
    out_dir: ./

With ``db: campaign.db`` the structures are added to an ASE database instead of
writing xyz-files and tables, see :doc:`database`.

- **out_dir** (default value: *./*): specifies the path to the output directory. If you use a relative path, do not forget that it is relative to the working directory from which the script is run, not to the directory where the input file is located.


Structure
^^^^^^^^^

Parameters describing structure of a complex:

.. code-block:: yaml
    
    # structure
    name: RhCl_MeCN_bipy
    geom: SP
    res-structs: 1
    # via complex
    complex: "[Cl-:1][Rh+]1([N:2]#CC)[N:3]2=CC([*])=CC=C2C2=[N:4]1C=C([*])C=C2 |$;;;;;;;;_R2;;;;;;;;_R1;;$,c:8,10,19,t:5,16,C:0.0,2.1,5.4,13.14|"

- **name**: a name of a system which will be used in names of output files.

- **geom**: molecular geometry of a metal complex:
  
  - "OH" for octahedral geometry;
  - "SP" for square-planar geometry;
  - "TET" for tetrahedral geometry;
  - "SPY" for square-pyramidal geometry;
  - "TBP" for trigonal-bipyramidal geometry;
  - "SAN" for sandwich geometry (two opposed haptic ligands).

- **res-structs** (default value: *1*): the number of resonance structures used to compare complex stereomers. This parameter is required for symmetric polydentate ligands with asymmetric standard resonance structures only (see the "Issue of resonance structures" subsection in the "Complex initialization" section of :ref:`cookbook <cookbook link>`).

- **complex**: ChemAxon/RDKit SMILES of the complex to generate (see the :ref:`Input SMILES<input link>` section for the details).

The other way to define a complex is to provide SMILES of ligands and central atom:

.. code-block:: yaml

    # define structure via ligands & CA
    ligands:
      - "[*]C1=C[N:4]=C(C=C1)C1=[N:3]C=C([*])C=C1 |$_R1;;;;;;;;;;;_R2;;$,c:3,5,13,t:1,8,10|"
      - "[N:2]#CC"
      - "[Cl-:1]"
    CA: "[Rh+]"

- **ligands**: a list of ligands' SMILES.

- **CA**: SMILES of the central atom.

.. warning::
    System structure must be specified either via **complex** or via **ligands** and **CA**.

`Example <https://github.com/EPiCs-group/epic-mace/tree/master/examples/01_complex>`_ of both approaches to specify a structure of a complex.


Stereomer search
^^^^^^^^^^^^^^^^

Parameters of a stereomer search:

.. code-block:: yaml

    # stereomer-search
    regime: all # all, CA, ligands, none
    exhaustive: false # true
    get-enantiomers: false # true
    numbering: template # legacy
    iupac-suffix: false # true
    trans-cycle: no # if no, trans-position for DA-DA donor atoms not allowed
    mer-rule: true # false

- **regime** (default value: *all*): type of the stereomer search:
    
    - *all*: iterates over all stereocenters, coordinated N, P, S and Se atoms included (`example <https://github.com/EPiCs-group/epic-mace/tree/master/examples/02_stereomers_all>`_);
    - *ligands*: iterates over ligand's stereocenters only (`example <https://github.com/EPiCs-group/epic-mace/tree/master/examples/03_stereomers_ligands>`_);
    - *CA*: changes configuration of central atom only (`example <https://github.com/EPiCs-group/epic-mace/tree/master/examples/04_stereomers_CA>`_);
    - *none*: do not search for other stereomers (`example <https://github.com/EPiCs-group/epic-mace/tree/master/examples/01_complex>`_).

- **exhaustive** (default value: *false*): if *true*, no stereomer is removed by the rules below; 3D generation is tried for all of them, and the outcome is written to a report file (see :ref:`exhaustive link`). Recommended for the first search for a new ligand.

- **get-enantiomers** (default value: *false*): if *true*, generates all possible enantiomers; otherwise leaves only one complex for an enantiomeric pair.

- **numbering** (default value: *template*): order of atoms in xyz-files and of isomers (see :ref:`numbering link`). With *template*, the central atom comes first, then the donor atoms, the other atoms of the core and the substituents; the atoms of the core have the same numbers for all substituents and all isomers, the isomers are sorted by their family codes, and of two enantiomers the one with the smaller code is kept. With *legacy*, the order of the previous versions is used. In both cases the tables ``<name>_isomers.csv`` and ``<name>_conformers.csv`` are written to the output directory.

- **iupac-suffix** (default value: *false*): if *true*, the IUPAC stereodescriptor of the isomer is added to the names of xyz-files, e.g. ``<name>_iso0_OC-6-32-C.xyz``; a prime is written as "p". The descriptors are always printed and written to the tables (see :ref:`iupac link`).

- **trans-cycle** (default value: *no*): minimal size of a chelate ring (number of atoms, the central atom included) whose two donor atoms may be trans to each other. If *no*, such an arrangement is considered impossible (`example <https://github.com/EPiCs-group/epic-mace/tree/master/examples/06_trans_pos>`_).

- **mer-rule** (default value: *false*): if *true*, applies empirical rule forbidding fac- configuration for the "rigid" DA-DA-DA fragments of the ligand, such as terpyridine (`example <https://github.com/EPiCs-group/epic-mace/tree/master/examples/05_mer_rule>`_). The rule is right for most ligands but not for all; see :doc:`parameters` and **exhaustive**.


Conformer generation
^^^^^^^^^^^^^^^^^^^^

Parameters of generation of 3D atomic coordinates:

.. code-block:: yaml

    # conformer-generation
    num-confs: 3
    rms-thresh: 0.1
    max-embed-time: 60

- **num-confs** (default value: *10*): number of conformers to generate.

- **rms-thresh** (default value: *0.1*): if the RMSD between two conformers is less than this threshold (in Å), the one with the higher energy is dropped. The default removes only duplicates, a larger value such as *0.5* also similar conformers, and *0* keeps all of them.

  Hydrogen atoms on carbon are not compared. Turned phenyl rings and exchanged equal substituents or ligands are not a difference, and neither is the mirror image of an achiral complex.
  Complexes with several equal ligands therefore often have fewer conformers than **num-confs**.

- **max-embed-time** (default value: *no*): time limit in seconds for one conformer, all attempts together. An isomer is given up if its first conformer is not found in this time. Without a limit, an isomer that cannot be built can take minutes. RDKit versions without the ``timeout`` parameter finish the running attempt first.


CPU cores
^^^^^^^^^

.. code-block:: yaml

    cores: 8

- **cores** (default value: all cores): number of CPU cores for the generation. The stereomers and conformers of all complexes of the run are shared out among this number of processes. Short jobs, of about a second, use one process only.

  The structures do not depend on the number of cores: each conformer has its own random seed, which is defined by the stereomer. Only **max-embed-time** can make a difference, since every core is slower when all of them are busy.

  A complex is saved as soon as it is ready, so the order in the output and in the database can differ from that of the substituents. ``Ctrl+C`` stops all processes. The complexes that were reported until then are saved, and with ``--db`` the same command continues with the others. If the memory is full, or if the computer is needed for other work, use fewer cores.


Filtering conformers
^^^^^^^^^^^^^^^^^^^^

Parameters of representative selection of low-energy conformers:

.. code-block:: yaml

    # conformer post-processing
    num-repr-confs: no # or positive integer
    e-rel-max: 25.0 # kcal/mol
    drop-close-energy: true # false

- **num-repr-confs** (default value: *no*): maximal number of representative conformers to return after filtering all generated conformers. If *no*, no post-processing is applied to the generated conformers.

- **e-rel-max** (default value: *25.0*): maximal relative energy of conformer not to be dropped from consideration.

- **drop-close-energy** (default value: *false*): if *true*, drops one of two conformers with difference in energy less than 0.1 kcal/mol.

`Example <https://github.com/EPiCs-group/epic-mace/tree/master/examples/08_Mn_CNP_chemilab>`_ of post-filtering of a large number of generated conformers.


Substituents
^^^^^^^^^^^^

Substituent info for modifying the core structure:

.. code-block:: yaml

    # substituents
    substituents-file: substituents.yaml # default
    R1: # name: SMILES must be defined in substituents file
      - H
      - NMe2
      - OMe
    R2:
      - H
      - CN
      - NO2

- **substituents-file** (default value: *./substituents.yaml*): path to a YAML-formatted file containing substituents' name-SMILES mapping. Each substituent must contain exactly one dummy atom designating the place of attachment. For the moment only monovalent substituents are supported. If an input system does not contain substituent, the substituents' file will be ignored.

  .. code-block:: yaml
      
      # Alk/Ar
      H: "[*][H]"
      Me: "[*]C"
      Ph: "[*]c1ccccc1"
      # *-oxy
      OH: "[*]O"
      OMe: "[*]OC"
      OAc: "[*]OC(=O)C"
      # amino
      NH2: "[*]N"
      NMe2: "[*]N(C)C"
      # halogens
      F: "[*]F"
      Cl: "[*]Cl"
      Br: "[*]Br"
      I: "[*]I"
      # acceptors
      CN: "[*]C#N"
      NO2: "[*]N(=O)=O"

- **R1**, **R2**, etc.: lists of substituent names specified in the substituents' file. Indices of indicated substituents must correspond to those in an input structure.

Some `examples <https://github.com/EPiCs-group/epic-mace/tree/master/examples/07_subs>`_ of using substituents.


Command line arguments
----------------------

In addition to using an input file, the program can be run using the appropriate command line arguments. Thus, the input file discussed above would correspond to the following command:

.. code-block:: bash

    epic-mace ./ --name RhCl_MeCN_bipy --geom SP --ligands "[*]C1=C[N:4]=C(C=C1)C1=[N:3]C=C([*])C=C1 |$_R1;;;;;;;;;;;_R2;;$,c:3,5,13,t:1,8,10|" "[N:2]#CC" "[Cl-:1]" --CA "[Rh+]" --mer-rule --num-confs 3 --rms-thresh 1.0 --R1 H NMe2 OMe --R2 H CN NO2

We omitted **res-structs**, **substituents-file**, the other arguments of the **stereomer search** group and all arguments of the **filtering conformers** group, since they have default values (without **num-repr-confs** the conformers are not filtered). For more details see the help message:

.. code-block:: bash
    
    epic-mace -h


.. _YAML: https://yaml.org/


