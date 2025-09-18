import os
from .utils import read_file
from .utils import renumber_A_proteins, renumber_B
from .utils import get_cl_df
from .utils import get_cl_df2
from omegaconf import OmegaConf
import pandas as pd
import subprocess
import shutil
# from SUBUNITS import subunit_dict

# Get the directory containing this script
SCRIPT_DIR = os.path.dirname(os.path.abspath(__file__))
PROJECT_ROOT = os.path.dirname(os.path.dirname(SCRIPT_DIR))  # Go up two levels from itops/haddock/
TEMPLATES_DIR = os.path.join(PROJECT_ROOT, 'templates')

def replace_chain_id(input_file, output_file, old_chain, new_chain):
    """Python replacement for pdb_rplchain command"""
    try:
        with open(input_file, 'r') as infile, open(output_file, 'w') as outfile:
            for line in infile:
                if line.startswith(('ATOM', 'HETATM', 'TER')):
                    # Chain ID is at position 21 (0-indexed) in PDB format
                    if len(line) > 21 and line[21] == old_chain:
                        line = line[:21] + new_chain + line[22:]
                outfile.write(line)
        return True
    except Exception as e:
        print(f"Error replacing chain ID: {e}")
        return False

def run_pdb_command(command, fallback_func=None):
    """Run a PDB command with fallback to Python implementation"""
    try:
        result = subprocess.run(command, shell=True, capture_output=True, text=True)
        if result.returncode != 0:
            print(f"Warning: Command failed: {command}")
            print(f"Error: {result.stderr}")
            if fallback_func:
                return fallback_func()
            return False
        return True
    except Exception as e:
        print(f"Error running command {command}: {e}")
        if fallback_func:
            return fallback_func()
        return False

def copy_prev_run_data(SUBUNIT_DIR, PREV_RUN_DIR, RUN_DIR, A_NAME, B):
        
    """Copy the already docked structure to the data directory.
    """
    # Read the already-docked file
    os.system(f"gunzip -c {PREV_RUN_DIR}/7_seletopclusts/cluster_1_model_1.pdb.gz > {PREV_RUN_DIR}/7_seletopclusts/cluster_1_model_1.pdb")
    protein_A=read_file(f'{PREV_RUN_DIR}/7_seletopclusts/cluster_1_model_1.pdb')

    # Copy B protein files
    os.system(f"cp {SUBUNIT_DIR}/{B}.pdb {RUN_DIR}/")
    os.system(f"cp {SUBUNIT_DIR}/{B}.pdb docking-protein-protein/data/")
    
    # Replace chain A with B using Python fallback
    input_file_B = f"docking-protein-protein/data/{B}.pdb"
    output_file_B = f"docking-protein-protein/data/{B}_B.pdb"
    
    def fallback_chain_B():
        return replace_chain_id(input_file_B, output_file_B, 'A', 'B')
    
    command_B = f"pdb_rplchain -A:B {input_file_B} > {output_file_B}"
    success_B = run_pdb_command(command_B, fallback_chain_B)
    
    if not success_B:
        print(f"Error: Chain replacement failed for {output_file_B}, using original file")
        return

    # Copy A protein files
    os.system(f"cp {PREV_RUN_DIR}/7_seletopclusts/cluster_1_model_1.pdb docking-protein-protein/data/{A_NAME}.pdb")
    
    # Replace chain B with A using Python fallback
    input_file_A = f"docking-protein-protein/data/{A_NAME}.pdb"
    output_file_A = f"docking-protein-protein/data/{A_NAME}_A.pdb"
    
    def fallback_chain_A():
        return replace_chain_id(input_file_A, output_file_A, 'B', 'A')
    
    command_A = f"pdb_rplchain -B:A {input_file_A} > {output_file_A}"
    success_A = run_pdb_command(command_A, fallback_chain_A)
    
    if not success_A:
        print(f"Error: Chain replacement failed for {output_file_A}, using original file")
        return

    # Renumber residues (this might also need a fallback if pdb_reres is not available)
    command_reres = f"pdb_reres -1 docking-protein-protein/data/{A_NAME}_A.pdb > docking-protein-protein/data/{A_NAME}_A_RN.pdb"
    success_reres = run_pdb_command(command_reres)
    
    if not success_reres:
        print(f"Error: Residue renumbering failed, using original file for {A_NAME}_A_RN.pdb")
        return

def copy_run_data(SUBUNIT_DIR, RUN_DIR, A_NAME, B):
        
    """Copy the already docked structure to the data directory.
    """
    # Copy files
    os.system(f"cp {SUBUNIT_DIR}/{A_NAME}.pdb docking-protein-protein/data/{A_NAME}_A_RN.pdb")
    
    os.system(f"cp {SUBUNIT_DIR}/{B}.pdb {RUN_DIR}/")
    os.system(f"cp {SUBUNIT_DIR}/{B}.pdb docking-protein-protein/data/")
    
    # Replace chain A with B using Python fallback
    input_file = f"docking-protein-protein/data/{B}.pdb"
    output_file = f"docking-protein-protein/data/{B}_B.pdb"
    
    def fallback_chain_replacement():
        return replace_chain_id(input_file, output_file, 'A', 'B')
    
    command = f"pdb_rplchain -A:B {input_file} > {output_file}"
    success = run_pdb_command(command, fallback_chain_replacement)
    
    if not success:
        print(f"Failed to create {output_file}")
        # both methods fail
        print(f"Error: Chain replacement failed, using original file for {output_file}")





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


    template_path = os.path.join(TEMPLATES_DIR, 'haddock_docking_template.cfg')
    with open(template_path) as data:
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