'''Generates example of the input file for epic-mace CLI tool'''

#%% Imports

import sys, os
import argparse

from mace.__main__ import MaceInputError


#%% Dummy texts

TEXT_SUBS = '''# name: SMILES
# Alk/Ar
H: "[*][H]"
Me: "[*]C"
Et: "[*]CC"
Pr: "[*]CCC"
iPr: "[*]C(C)C"
Bu: "[*]CCCC"
Ph: "[*]c1ccccc1"
# *-oxy
OH: "[*]O"
OMe: "[*]OC"
OEt: "[*]OCC"
OPr: "[*]OCCC"
OiPr: "[*]OC(C)C"
OBu: "[*]OCCCC"
OPh: "[*]Oc1ccccc1"
OAc: "[*]OC(=O)C"
# amino
NH2: "[*]N"
NHMe: "[*]NC"
NMe2: "[*]N(C)C"
# halogens
F: "[*]F"
Cl: "[*]Cl"
Br: "[*]Br"
I: "[*]I"
# acceptors
CN: "[*]C#N"
NO2: "[*]N(=O)=O"
CO2Me: "[*]C(=O)OC"
CO2Et: "[*]C(=O)OCC"
Ac: "[*]C(=O)C"
'''

TEXT_INPUT = '''# example of epic-mace input file

# output directory
out_dir: ./
#db: campaign.db # adds the structures to an ASE database instead of writing xyz-files
#multiplicity: 1 # spin multiplicity to store in the database; default: lowest possible

# structure
name: RhCl_MeCN_bipy
geom: SP
res-structs: 1
# define structure via ligands & CA
ligands:
  - "[*]C1=C[N:4]=C(C=C1)C1=[N:3]C=C([*])C=C1 |$_R1;;;;;;;;;;;_R2;;$,c:3,5,13,t:1,8,10|"
  - "[N:2]#CC"
  - "[Cl-:1]"
CA: "[Rh+]"
## via complex (use either ligands & CA or complex)
#complex: "[Cl-:1][Rh+]1([N:2]#CC)[N:3]2=CC([*])=CC=C2C2=[N:4]1C=C([*])C=C2 |$;;;;;;;;_R2;;;;;;;;_R1;;$,c:8,10,19,t:5,16,C:0.0,2.1,5.4,13.14|"

# stereomer-search
regime: all # all, CA, ligands, none
exhaustive: false # if true, rules do not remove stereomers; see <name>_stereomers.txt
get-enantiomers: false # true
numbering: template # legacy: order of atoms and isomers of the previous versions
iupac-suffix: false # if true, xyz-files are named <name>_iso0_OC-6-32-C.xyz
trans-cycle: no # if no, trans-position for DA-DA donor atoms not allowed
mer-rule: true # false

# conformer-generation
num-confs: 3
rms-thresh: 0.1
max-embed-time: no # or a time limit in seconds for one conformer
cores: no # number of CPU cores; no: all

# conformer post-processing
num-repr-confs: no # or positive integer
e-rel-max: 25.0 # kcal/mol
drop-close-energy: true # false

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

'''


#%% Functions

def read_args():
    '''Reads CLI arguments'''
    # parser
    parser = argparse.ArgumentParser(
        prog = 'epic-mace-quickstart',
        description = 'Generates example of the input file for epic-mace CLI tool'
    )
    parser.add_argument(
        'path_dir', type = str, default = './', nargs = '?',
        help = 'Directory of epic-mace project'
    )
    parser.add_argument(
        '--force', action = 'store_true',
        help = 'overwrite existing mace_input.yaml and substituents.yaml'
    )
    # get arguments
    args = parser.parse_args()
    if not os.path.isdir(args.path_dir):
        raise MaceInputError(f'Output directory does not exist: {args.path_dir}')
    exist = [name for name in ('mace_input.yaml', 'substituents.yaml')
             if os.path.exists(os.path.join(args.path_dir, name))]
    if exist and not args.force:
        raise MaceInputError(f'{" and ".join(exist)} already exist in {args.path_dir}; '
                             'use --force to overwrite')
    
    return args


def main():
    '''Writes mace_input.yaml and substituents.yaml'''
    # get arguments
    try:
        args = read_args()
    except MaceInputError as e:
        print(e, file = sys.stderr)
        sys.exit(1)
    # save files
    with open(os.path.join(args.path_dir, 'substituents.yaml'), 'w', encoding = 'utf-8') as outf:
        outf.write(TEXT_SUBS)
    with open(os.path.join(args.path_dir, 'mace_input.yaml'), 'w', encoding = 'utf-8') as outf:
        outf.write(TEXT_INPUT)
    
    return


#%% Main code

if __name__ == '__main__':
    
    main()


