import pandas as pd
import numpy as np
from collections import defaultdict
import os
import more_itertools as mit


CONF = 90

def get_ATOM_begin(file_content):
    
    for il, i in enumerate(file_content):
        if i.startswith('ATOM'):
            break
    return il

def get_ATOM_end(atom_begin, file_content):
        
    for il in range(atom_begin, len(file_content)):
        if not file_content[il].startswith('ATOM'):
            break
    return il


def get_match_start(sub_seq, seq):
    # seq=ino80
    n = len(sub_seq)
    a  = np.where([sub_seq == seq[i:i + n] for i in range(len(seq)-n + 1)])
    return a

def read_file(path):
        
    # file = open('For_Paper_05142024/Integrative_Modeling_MD-main/AWSEM_INO80_complex_for_Gihan/subunits/PDB_INO80_full/Ies1.pdb')
    file = open(path)
    file = file.readlines()

    return file

def get_seq(pdb_data):
    
    atom_begin = get_ATOM_begin(pdb_data)
    atom_end = get_ATOM_end(atom_begin, pdb_data)
    
    # print(atom_begin, atom_end)
    
    _seq = [pdb_data[i][17:20] for i in range(atom_begin, atom_end )]
    resid = [ int(pdb_data[i][22:26]) for i in range(atom_begin, atom_end )]

    conf = [ float(pdb_data[i][61:66]) for i in range(atom_begin, atom_end )]

    return _seq, resid, conf
    

    
def get_start_locs(resd):
    """
    resd = dataframe containing seq names and resids 
    """
    
    first_found=False
    start_locs=[]
    for i in resd.index:
        # if not first_found:
        if resd.loc[i, 'resid'] == 1 and not first_found:
            first_found = True
            start_locs.append(i)
        elif resd.loc[i, 'resid'] != 1 and first_found:
            first_found=False
            continue
            
    return start_locs

def renumber_A_proteins(res_nums):
        
    rnames = list(res_nums.keys())
    rnums = list(res_nums.values())
    
    from collections import defaultdict
    
    o2n = defaultdict()
    
    n_prev=0
    start=1
    for rname, rnums in res_nums.items():
        # print(rname, rnums)
        o2n[rname] = dict(np.column_stack([np.arange(start, rnums+1), np.arange( n_prev+1, n_prev + rnums + 1)]))
        n_prev+=rnums

    return o2n

# ((((Ino80:NHP10):Ies2):RVB12):ARP5):ARP8. 

# Please see that NHP10, ARP5, and ARP8 are modules. 

# NHP10 follows this order: ((Nhp10:Ies3):Ies1):Ies5; 
# ARP5 follows this order: Arp5:Ies6; 
# ARP8 follows this order: (((Arp8:Act):Arp4):Taf14):Ies4. 


# if __name__ == "__main__":
class Memory:
    def __init__(self, protein_name, cl_data_path, res_dict, subunit_dir):

        self.protein_name = protein_name
        self.cross_links = pd.read_csv(cl_data_path)
        self.res_dict = res_dict
        self.o2n_A = renumber_A_proteins(res_dict)
        
        # df1 = pd.read_excel('../cross-linking-data/1-s2.0-S0092867413010106-mmc1.xlsx', skiprows=1)
        # df2 = pd.read_excel('../cross-linking-data/1-s2.0-S0092867413010106-mmc2.xlsx', skiprows=1)

        # df1 = df1[['Protein1',	'Protein2',	'Pos1',	'Pos2']]
        # df2 = df2[['Protein1',	'Protein2',	'Pos1',	'Pos2']]

        # df1.Protein1.unique()
        # df1.Protein2.unique()
        # dfc = pd.concat([df1,df2], axis=0)
        # res_nums_A = {'Arp5':755, 'Ies6':166}
        # res_nums_B = {'Arp4':489}
        # res_nums_A={'Arp8':881, 'Act':375, 'Arp4':489, 'Taf14':244, 'Ies4':116}
        # o2n_A = renumber_A_proteins(res_nums_A)

        # self.subunit_dir = '/Users/pana982/itops/emsl-60699-itops/itops/md/assets/SUBUNITS'
        # Convert relative path to absolute path to avoid path resolution issues
        self.subunit_dir = os.path.abspath(subunit_dir)

    def create_memory(self):
            
        entries=[]
        res_names = list(self.res_dict.keys())
        res_total = sum(list(self.res_dict.values()))
        
        # Filter out proteins that don't have corresponding PDB files
        available_proteins = []
        for name in res_names:
            pdb_file_path = f'{self.subunit_dir}/{name}.pdb'
            if os.path.exists(pdb_file_path):
                available_proteins.append(name)
            else:
                print(f"Warning: PDB file for {name} not found at {pdb_file_path}. Skipping...")
        
        for name in available_proteins:
                
            prot = read_file(f'{self.subunit_dir}/{name}.pdb')
            
            # get seq and resid information
            seq, resid, conf = get_seq(prot)
            resd = pd.DataFrame(zip(seq, resid, conf), columns=['resname', 'resid', 'conf'])

            high_conf = list(set(resd[resd.conf > CONF].resid.unique()))

            o = [list(group) for group in mit.consecutive_groups(high_conf)]

            groups = [ (min(i), max(i)) for i in o]
            # get the difference between max and min and add 1 to get the entry before last in the .mem file
            for g in groups:
                res_begin = g[0] # starting residue of the individual protein
                res_begin_master = self.o2n_A[name][res_begin] # starting residue of the master protein complex
                nres_to_add = (g[1] - g[0]) + 1 # this is the number of residues to add


                entry = f'./Memory/{name}.gro {res_begin_master} {res_begin} {nres_to_add} 30.0'
                entries.append(entry)
                    # file.write(entry + "\n")
        print(entries)
        with open(f"{self.protein_name}/{self.protein_name}.mem", "w") as file:
            file.write("[Target]" + "\n")
            file.write(f"{self.protein_name}" + "\n\n")
            file.write("[Memories]" + "\n")
            for entry in entries:
                file.write(entry + "\n")

