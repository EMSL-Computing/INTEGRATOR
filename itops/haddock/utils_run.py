import os
from .utils import read_file
from .utils import renumber_A_proteins, renumber_B
from .utils import get_cl_df
from .utils import get_cl_df2
from omegaconf import OmegaConf
import pandas as pd
# from SUBUNITS import subunit_dict

def copy_prev_run_data(SUBUNIT_DIR, PREV_RUN_DIR, RUN_DIR, A_NAME, B):
        
    """Copy the already docked structure to the data directory.
    """
    # # read the already-docked file
    os.system(f"gunzip -c {PREV_RUN_DIR}/7_seletopclusts/cluster_1_model_1.pdb.gz > {PREV_RUN_DIR}/7_seletopclusts/cluster_1_model_1.pdb")
    protein_A=read_file(f'{PREV_RUN_DIR}/7_seletopclusts/cluster_1_model_1.pdb')


    os.system(f"cp {SUBUNIT_DIR}/{B}.pdb {RUN_DIR}/")
    os.system(f"cp {SUBUNIT_DIR}/{B}.pdb docking-protein-protein/data/")
    os.system(f"pdb_rplchain -A:B docking-protein-protein/data/{B}.pdb > docking-protein-protein/data/{B}_B.pdb")

    os.system(f"cp {PREV_RUN_DIR}/7_seletopclusts/cluster_1_model_1.pdb docking-protein-protein/data/{A_NAME}.pdb")
    os.system(f"pdb_rplchain -B:A docking-protein-protein/data/{A_NAME}.pdb > docking-protein-protein/data/{A_NAME}_A.pdb")
    os.system(f"pdb_reres -1 docking-protein-protein/data/{A_NAME}_A.pdb > docking-protein-protein/data/{A_NAME}_A_RN.pdb")


def copy_run_data(SUBUNIT_DIR, RUN_DIR, A_NAME, B):
        
    """Copy the already docked structure to the data directory.
    """
    # # read the already-docked file


    os.system(f"cp {SUBUNIT_DIR}/{A_NAME}.pdb docking-protein-protein/data/{A_NAME}_A_RN.pdb")
    
    os.system(f"cp {SUBUNIT_DIR}/{B}.pdb {RUN_DIR}/")
    os.system(f"cp {SUBUNIT_DIR}/{B}.pdb docking-protein-protein/data/")
    os.system(f"pdb_rplchain -A:B docking-protein-protein/data/{B}.pdb > docking-protein-protein/data/{B}_B.pdb")





def get_old2new_residue_dict(res_nums_A, res_nums_B):    
    o2n_A = renumber_A_proteins(res_nums_A)
    o2n_B = renumber_B(res_nums_B)
    o2n_A.update(o2n_B)

    return o2n_A

def get_cross_link_df(res_nums_A, res_nums_B, dfc, o2n_A):
        
    d2 = get_cl_df2(dfc, o2n_A)
    combined = list(res_nums_A.keys())
    old2new = {i:'_'.join(combined) for i in combined}


    B  = list(res_nums_B.keys())[0]
    old2new.update({ B: B})


    d2_copy = d2.copy()

    d2_copy.Protein1 = d2_copy.Protein1.map(old2new)
    d2_copy.Protein2 = d2_copy.Protein2.map(old2new)


    segid_map = {'A': '_'.join(combined), 'B': B}
    prt2id = {v:k for k,v in segid_map.items()}


    d2_copy.reset_index(drop=True, inplace=True)
    df = d2_copy.copy()

    return df, prt2id

def create_restraint_entries(df, prt2id):
        
    res=[]
    for i in df.index:
        prt1 = df.loc[i, 'Protein1']
        prt2 = df.loc[i, 'Protein2']

        
        res1 = df.loc[i, 'Pos1']
        res2 = df.loc[i, 'Pos2']

        chain1 = prt2id[prt1]
        chain2 = prt2id[prt2]

        
        res.append(f"assign (segid {chain1} and resid {res1} and name CB) (segid {chain2} and resid {res2} and name CB) 20.0 10.0 0.0")

    return res

def write_restraints_file(res, RUN_NAME):    
    with open(f'docking-protein-protein/data/restraints_filtered_{RUN_NAME}.tbl', 'w') as f:

        for line in res:
            f.write(f"{line}\n")

    print(f"The restraints file `restraints_filtered_{RUN_NAME}.tbl` has been created in the directory `docking-protein-protein/data`")


def write_config(RUN_NAME, A_NAME, B):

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

    print(f"The config file `docking-protein-protein-cltsel-test-2-{RUN_NAME}.cfg` has been created in the directory `docking-protein-protein`")


class HaddockRun:
    def __init__(self, DATA_DIR, SUBUNIT_DIR, cl_path, subunit_config_path):

        self.DATA_DIR = DATA_DIR
        self.SUBUNIT_DIR = SUBUNIT_DIR


        conf = OmegaConf.load(subunit_config_path)
        self.subunit_dict = conf['subunit_dict']

        self.dfc = pd.read_csv(cl_path)

        os.makedirs('docking-protein-protein/data', exist_ok=True)

    def create_docking_input(self, A, B, PREV_RUN_DIR):

        res_nums_A = {i:self.subunit_dict[i] for i in A}
        res_nums_B = {B:self.subunit_dict[B]}


        A_NAME = '_'.join(list(res_nums_A.keys()))
        RUN_NAME = A_NAME + '_' + B
        RUN_DIR = os.path.join('docking-protein-protein', RUN_NAME)
        os.makedirs( RUN_DIR, exist_ok=True )

        if PREV_RUN_DIR:
            copy_prev_run_data(self.SUBUNIT_DIR, PREV_RUN_DIR, RUN_DIR, A_NAME, B)
        else:
            copy_run_data(self.SUBUNIT_DIR, RUN_DIR, A_NAME, B)

        o2n_A = get_old2new_residue_dict(res_nums_A, res_nums_B)

        df, prt2id = get_cross_link_df(res_nums_A, res_nums_B, self.dfc, o2n_A)

        res = create_restraint_entries(df, prt2id)

        write_restraints_file(res, RUN_NAME)

        write_config(RUN_NAME, A_NAME, B)