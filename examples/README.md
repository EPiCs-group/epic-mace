# Examples of the command-line tool

Each directory contains the input files, the printed output (`log...`) and the results: a directory with the xyz-files of the stereomers, and the tables `..._isomers.csv` and `..._conformers.csv`. The output was generated with epic-mace 1.0.0rc1 and RDKit 2026.09 by commands like

```bash
cd 01_complex
epic-mace --input input_complex.yaml > log_complex
```

The generation of 3D structures starts from random numbers, so the coordinates and energies of a new run differ slightly. The keys of the input files are explained in the [documentation](https://epic-mace.readthedocs.io/en/latest/source/cli.html).

| Example | Shows |
| --- | --- |
| [01_complex](01_complex) | the two ways to describe a complex: SMILES of the complex, or of the ligands and the metal |
| [02_stereomers_all](02_stereomers_all) | search over the metal centre and the stereocentres of the ligands (`regime: all`) |
| [03_stereomers_ligands](03_stereomers_ligands) | search over the stereocentres of the ligands only (`regime: ligands`) |
| [04_stereomers_CA](04_stereomers_CA) | search over the metal centre only (`regime: CA`) |
| [05_mer_rule](05_mer_rule) | the meridional rule (`mer-rule`): with it, only *mer*-[RuCl₃(terpy)] is generated, without it also the strained *fac* isomer |
| [06_trans_pos](06_trans_pos) | a long diamine that can bind in *trans* positions (`trans-cycle`) |
| [07_subs](07_subs) | substituents: two different sites, two sites with the same list, and one site that occurs twice; they are defined in [default_subs.yaml](default_subs.yaml) |
| [08_Mn_CNP_chemilab](08_Mn_CNP_chemilab) | binding modes of a hemilabile CNP ligand at Mn(I), with the lowest of 50 conformers |
| [09_haptic_ligands](09_haptic_ligands) | haptic ligands: σ-H₂, alkene, allyl, Cp and Cp* |

[generate_complexes.ipynb](generate_complexes.ipynb) is a notebook for the same workflow in Python, from the definition of a complex to the xyz-files.
