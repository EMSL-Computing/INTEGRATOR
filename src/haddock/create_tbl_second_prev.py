import pandas as pd
import numpy as np
from collections import defaultdict
import os

# from utils_second import get_ATOM_begin, get_ATOM_end
from utils_second import get_match_start, read_file
from utils_second import get_seq, get_start_locs, get_cl_df
from utils_second import renumber_A_proteins, renumber_B
from utils_second import get_cl_df2
import argparse
from SUBUNITS import subunit_dict




# THIS HAS TO BE MANUALLY ENTERED
# subunit_dict={'Nhp10':203, 'Ies3':250, 'Ies1':692, 'Ies5':125}


if __name__ == "__main__":


    parser = argparse.ArgumentParser()
    parser.add_argument('--A',  nargs='+', help='Description for foo argument',  required=False)
    parser.add_argument('--B', help='Description for bar argument',  type=str, required=False)
    parser.add_argument('--prev_rundir', help='Description for bar argument',  type=str, required=False)
    args = parser.parse_args()





        
    # PREV_RUN_DIR='docking-protein-protein/Nhp10_Ies3'
    PREV_RUN_DIR=args.prev_rundir
    DATA_DIR='docking-protein-protein/data'
    SUBUNIT_DIR='../PDB_INO80_full/'



    # A  = ['Nhp10', 'Ies3']
    A  = args.A
    # B =  'Ies1'
    B =  args.B

    res_nums_A = {i:subunit_dict[i] for i in A}
    res_nums_B = {B:subunit_dict[B]}
    # res_nums_A = {'Nhp10':203, 'Ies3':250, 'Ies1':692}
    # res_nums_B = {'Ies5':125}

    A_NAME = '_'.join(list(res_nums_A.keys()))
    RUN_NAME = A_NAME + '_' + B
    RUN_DIR = os.path.join('docking-protein-protein', RUN_NAME)
    os.makedirs( RUN_DIR, exist_ok=True )


    print(res_nums_A)
    print(res_nums_B)
    print(RUN_DIR)

    dfc = get_cl_df()


    # # read the already-docked file
    # os.system(f"cp -r {PREV_RUN_DIR} {PREV_RUN_DIR}-safe")
    os.system(f"gunzip -c {PREV_RUN_DIR}/7_seletopclusts/cluster_1_model_1.pdb.gz > {PREV_RUN_DIR}/7_seletopclusts/cluster_1_model_1.pdb")
    protein_A=read_file(f'{PREV_RUN_DIR}/7_seletopclusts/cluster_1_model_1.pdb')

    # # get seq and resid information
    # seq, resid = get_seq(protein_A)
    # resd = pd.DataFrame(zip(seq, resid), columns=['resname', 'resid'])


    os.system(f"cp {SUBUNIT_DIR}/{B}.pdb {RUN_DIR}/")
    os.system(f"cp {SUBUNIT_DIR}/{B}.pdb docking-protein-protein/data/")
    os.system(f"pdb_rplchain -A:B docking-protein-protein/data/{B}.pdb > docking-protein-protein/data/{B}_B.pdb")

    os.system(f"cp {PREV_RUN_DIR}/7_seletopclusts/cluster_1_model_1.pdb docking-protein-protein/data/{A_NAME}.pdb")
    os.system(f"pdb_rplchain -B:A docking-protein-protein/data/{A_NAME}.pdb > docking-protein-protein/data/{A_NAME}_A.pdb")
    os.system(f"pdb_reres -1 docking-protein-protein/data/{A_NAME}_A.pdb > docking-protein-protein/data/{A_NAME}_A_RN.pdb")




    # read the new file
    # protein_B = read_file(f'{RUN_DIR}/{B}.pdb')
    # get seq and resid information
    # seq_ies5, resid_ies5 = get_seq(protein_B)


    o2n_A = renumber_A_proteins(res_nums_A)
    o2n_B = renumber_B(res_nums_B)
    o2n_A.update(o2n_B)


    d2 = get_cl_df2(dfc, o2n_A)
    combined = list(res_nums_A.keys())


    old2new = {i:'_'.join(combined) for i in combined}

    # old2new.update({"Ies5":'Ies5'})
    B  = list(res_nums_B.keys())[0]
    old2new.update({ B: B})


    d2_copy = d2.copy()

    d2_copy.Protein1 = d2_copy.Protein1.map(old2new)
    d2_copy.Protein2 = d2_copy.Protein2.map(old2new)


    # segid_map = {'A': 'Nhp10_Ies3_Ies1', 'B': 'Ies5'}
    segid_map = {'A': '_'.join(combined), 'B': B}
    prt2id = {v:k for k,v in segid_map.items()}


    d2_copy.reset_index(drop=True, inplace=True)
    df = d2_copy.copy()

    res=[]
    for i in df.index:
        prt1 = df.loc[i, 'Protein1']
        prt2 = df.loc[i, 'Protein2']

        
        res1 = df.loc[i, 'Pos1']
        res2 = df.loc[i, 'Pos2']

        chain1 = prt2id[prt1]
        chain2 = prt2id[prt2]

        
        res.append(f"assign (segid {chain1} and resid {res1} and name CB) (segid {chain2} and resid {res2} and name CB) 20.0 10.0 0.0")
    

    with open(f'docking-protein-protein/data/restraints_filtered_{RUN_NAME}.tbl', 'w') as f:

        for line in res:
            f.write(f"{line}\n")


    find_replace = {
        'run_dir = "A-B"' : f'run_dir = "{RUN_NAME}"', 
        '    "data/A.pdb",': f'    "data/{A_NAME}_A_RN.pdb",',
        '    "data/B.pdb"':f'    "data/{B}_B.pdb"',
        'ambig_fname = "data/restraints_filtered.tbl" #rigidbody' : f'ambig_fname = "data/restraints_filtered_{RUN_NAME}.tbl" #rigidbody',
        'ambig_fname = "data/restraints_filtered.tbl" #flexref' : f'ambig_fname = "data/restraints_filtered_{RUN_NAME}.tbl" #flexref',
        'ambig_fname = "data/restraints_filtered.tbl" #emref' : f'ambig_fname = "data/restraints_filtered_{RUN_NAME}.tbl" #emref',

                                                }



    with open('docking-protein-protein/docking-protein-protein-cltsel-test-2.cfg') as data:
        with open(f'docking-protein-protein/docking-protein-protein-cltsel-test-2-{RUN_NAME}.cfg', 'w') as new_data:
            for line in data:
                for key in find_replace:
                    if key in line:
                        line = line.replace(key, find_replace[key])
                new_data.write(line)