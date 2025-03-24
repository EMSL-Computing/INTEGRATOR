import pandas as pd
from collections import defaultdict
import os

from utils_first import create_tbl
import argparse
# from CONFIG import CROSS_LINK_FILE
from utils_second import get_cl_df
from utils_second import renumber_A_proteins, get_cl_df2
from biopandas.pdb import PandasPdb

residues = {'INO80':['Ino80', 'Ies2'], 'RVB122':['RVB122'], 'ARP5':['Arp5','Ies6'], 'NHP10': ['Nhp10', 'Ies3', 'Ies1', 'Ies5'],  'ARP8':['Arp8', 'Act', 'Arp4', 'Taf14', 'Ies4' ] }

subunit_dict={'Nhp10':203, 'Ies3':250, 'Ies1':692, 'Ies5':125, 'Arp5':755, 'Ies6':166, 'Arp8':881, 'Act':375, 'Arp4':489, 'Taf14':244, 'Ies4':116, 'Ino80':1489, 'Ies2':320, 'RVB122':5514}





if __name__ == '__main__':

    parser = argparse.ArgumentParser()
    # parser.add_argument('--A', help='Name of the protein A', type=str,  required=False)

    parser.add_argument('--A',  nargs='+', help='Description for foo argument',  required=False)
    parser.add_argument('--B',  nargs='+', help='Description for foo argument',  required=False)
    parser.add_argument('--prev_rundir', help='Description for bar argument',  type=str, required=False)
    args = parser.parse_args()

    # parser.add_argument('--B', help='Name of the protein B',  type=str, required=False)
    # parser.add_argument('--prev_rundir', help='Description for bar argument',  type=str, required=False)


    RES_A = args.A
    RES_B = args.B
    PREV_RUN_DIR=args.prev_rundir

    RES_A_NAME = '_'.join(RES_A)
    RES_B_NAME = RES_B[0]


    A = sum([residues[i] for i in RES_A ], [])
    B = sum([residues[i] for i in RES_B ], [])


    RUN_NAME = RES_A_NAME + '_' + RES_B_NAME


    res_nums_A = {i:subunit_dict[i] for i in A}
    res_nums_B = {i:subunit_dict[i] for i in B}


    o2n_A = renumber_A_proteins(res_nums_A)
    o2n_B = renumber_A_proteins(res_nums_B)
    o2n_A.update(o2n_B)


    DATA_DIR='docking-protein-protein/data/'

    # segid_map = {'A':'Nhp10', 'B':'Ies3'}
    # segid_map = {'A': A, 'B': B}
    # dir_name = '_'.join(list(segid_map.values()))
    # JOB_NAME= '_'.join(list(segid_map.values()))

    # dfc = pd.read_csv(CROSS_LINK_FILE)
    dfc = get_cl_df()
    d2 = get_cl_df2(dfc, o2n_A)

    combined_A = list(res_nums_A.keys())
    combined_B = list(res_nums_B.keys())

    old2new = {i:'_'.join(combined_A) for i in combined_A}
    old2newB = {i:'_'.join(combined_B) for i in combined_B}
    old2new.update(old2newB)



    d2_copy = d2.copy()
    d2_copy.Protein1 = d2_copy.Protein1.map(old2new)
    d2_copy.Protein2 = d2_copy.Protein2.map(old2new)


    segid_map = {'A': '_'.join(combined_A), 'B': '_'.join(combined_B)}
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
    # with open(f'./restraints_filtered_{RUN_NAME}.tbl', 'w') as f:

        for line in res:
            f.write(f"{line}\n")




    # create_tbl(dfc, segid_map, DATA_DIR, JOB_NAME)
    A_FILE_FROM_PREV = f"{PREV_RUN_DIR}/7_seletopclusts/cluster_1_model_1.pdb"
    # A_FILE_FROM_PREV = f"{PREV_RUN_DIR}/1_rigidbody/rigidbody_1.pdb"

    os.system(f"gunzip -c {PREV_RUN_DIR}/7_seletopclusts/cluster_1_model_1.pdb.gz > {A_FILE_FROM_PREV}")

    
    protein_A = PandasPdb().read_pdb(f'{A_FILE_FROM_PREV}')
    protein_A.df['ATOM']['chain_id'] = 'A'
    protein_A.to_pdb(f"docking-protein-protein/data/{RES_A_NAME}_RCHN.pdb")
    os.system(f"python pdb_reres2.py -1 docking-protein-protein/data/{RES_A_NAME}_RCHN.pdb > docking-protein-protein/data/{RES_A_NAME}_RN.pdb")


    protein_B = PandasPdb().read_pdb(f'./PDBS/{RES_B_NAME}.pdb')
    protein_B.df['ATOM']['chain_id'] = 'B'
    protein_B.to_pdb(f"docking-protein-protein/data/{RES_B_NAME}_RCHN.pdb")
    os.system(f"python pdb_reres2.py -1 docking-protein-protein/data/{RES_B_NAME}_RCHN.pdb > docking-protein-protein/data/{RES_B_NAME}_RN.pdb")




    find_replace = {
        'run_dir = "A-B"' : f'run_dir = "{RUN_NAME}"', 
        '    "data/A.pdb",': f'    "data/{RES_A_NAME}_RN.pdb",',
        '    "data/B.pdb"': f'    "data/{RES_B_NAME}_RN.pdb"',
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

