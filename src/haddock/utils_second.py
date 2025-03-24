import pandas as pd
import numpy as np
from collections import defaultdict
import os
from itertools import combinations
from CONFIG import CROSS_LINK_FILE


# def get_cl_df():
#     df1 = pd.read_excel('../cross-linking/1-s2.0-S0092867413010106-mmc1.xlsx', skiprows=1)
#     df2 = pd.read_excel('../cross-linking/1-s2.0-S0092867413010106-mmc2.xlsx', skiprows=1)

#     df1 = df1[['Protein1',	'Protein2',	'Pos1',	'Pos2']]
#     df2 = df2[['Protein1',	'Protein2',	'Pos1',	'Pos2']]

#     df1.Protein1.unique()
#     df1.Protein2.unique()

#     dfc = pd.concat([df1,df2], axis=0)

#     return dfc


def get_cl_df():

    dfc = pd.read_csv('cross_links_final.csv')

    return dfc



# def get_cl_df():
#     # df1 = pd.read_excel('../cross-linking/1-s2.0-S0092867413010106-mmc1.xlsx', skiprows=1)
#     # df2 = pd.read_excel('../cross-linking/1-s2.0-S0092867413010106-mmc2.xlsx', skiprows=1)

#     # df1 = df1[['Protein1',	'Protein2',	'Pos1',	'Pos2']]
#     # df2 = df2[['Protein1',	'Protein2',	'Pos1',	'Pos2']]

#     # df1.Protein1.unique()
#     # df1.Protein2.unique()

#     # dfc = pd.concat([df1,df2], axis=0)

#     # dfc = pd.read_csv('cross_links_final.csv')
#     dfc = pd.read_csv(CROSS_LINK_FILE)
    
#     return dfc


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
    
    print(atom_begin, atom_end)
    
    _seq = [pdb_data[i][17:20] for i in range(atom_begin, atom_end )]
    resid = [ int(pdb_data[i][22:26]) for i in range(atom_begin, atom_end )]

    return _seq, resid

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
        print(rname, rnums)
        o2n[rname] = dict(np.column_stack([np.arange(start, rnums+1), np.arange( n_prev+1, n_prev + rnums + 1)]))
        n_prev+=rnums

    return o2n


def renumber_B(res_nums_B):
    name = list(res_nums_B.keys())[0]
    value = list(res_nums_B.values())[0]
    
    o2n = defaultdict()
    o2n[ name ] = dict(np.column_stack([np.arange(1, value+1), np.arange( 1, value + 1)]))

    return o2n




def get_cl_df2(dfc, o2n_A):
        
    d=[]
    for i in list(o2n_A.keys()):
        d_1 = dfc[np.logical_and(dfc.Protein1 == i, dfc.Protein2 == i)]
        d.append(d_1)

    for c in list(combinations(list(o2n_A.keys()), 2)):
        prt1, prt2 = c
        
        d_1 = dfc[np.logical_and(dfc.Protein1 == prt1, dfc.Protein2 == prt2)]
        d_2 = dfc[np.logical_and(dfc.Protein1 == prt2, dfc.Protein2 == prt1)]

        d.append(d_1)
        d.append(d_2)

    d2 = pd.concat(d, axis=0)
    d2 = d2.drop_duplicates()
    d2.reset_index(drop=True, inplace=True)


    for i in d2.index:
        p1 = d2.loc[i, 'Protein1']
        p2 = d2.loc[i, 'Protein2']
        # if p1 == 'Ies3':
        d2.loc[i, 'Pos1'] = o2n_A[p1][d2.loc[i, 'Pos1']]
        # if p2 == 'Ies3':
        d2.loc[i, 'Pos2'] = o2n_A[p2][d2.loc[i, 'Pos2']]
        
    return d2