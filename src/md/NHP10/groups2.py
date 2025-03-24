import pandas as pd
from biopandas.pdb import PandasPdb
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


# THIS HAS TO BE MANUALLY ENTERED
subunit_dict={'Nhp10':203, 'Ies3':250, 'Ies1':692, 'Ies5':125}
# SUBUNIT_DIR='./PDB_INO80_full/'


A = list(subunit_dict.keys())
res_nums_A = {i:subunit_dict[i] for i in A}
dfc = get_cl_df()
o2n_A = renumber_A_proteins(res_nums_A)
d2 = get_cl_df2(dfc, o2n_A)


inter = d2[d2.Protein1 != d2.Protein2]
grps = inter.groupby(['Protein1', 'Protein2'])

from collections import defaultdict
final_grpups = []

for g, g_df in grps:

    # print(g_df)
    dup1 = g_df[g_df.duplicated(subset=['Pos1'], keep=False)]
    dup2 = g_df[g_df.duplicated(subset=['Pos2'], keep=False)]

    grpby_Pos = ['Pos1', 'Pos2'][ np.argmax((dup1.shape[0], dup2.shape[0])) ]

    # print(g, grpby_Pos)
    # g_grps = g_df.groupby('Pos1')
    g_grps = g_df.groupby(grpby_Pos)
    for i in g_grps:
        # print(i[1])
        final_grpups.append(i[1])


 
def distance_between(df1, df2):
    dist = np.sum((df1.values - df2.values)**2)**.5
    return dist

prots=[]
for g in final_grpups:
    grp1 = list(set(g.Protein1.values))
    grp2 = list(set(g.Protein2.values))
    prots += grp1+grp2
    


gc=4
input_file_entries=[]
groups_dat_entries=[]
# grp_ids = defaultdict()
# grp_sigs = []

grp_counts = defaultdict()
sig2name = defaultdict()
for n in list(set(prots)):
    grp_counts[n] = 0

for g in final_grpups:
    
    res1 = list(set(g.Pos1.values))
    res2 = list(set(g.Pos2.values))
    
    grp1 = list(set(g.Protein1.values))
    grp2 = list(set(g.Protein2.values))


    grp1_prot = grp1[0]
    grp2_prot = grp2[0]

    pos1 = [3*i-2 for i in res1]
    pos2 = [3*i-2 for i in res2]

    pos1_str = [str(i) for i in pos1]
    pos2_str = [str(i) for i in pos2]

    
    res1_str = [str(i) for i in res1]
    res2_str = [str(i) for i in res2]

    pos1_str = ' '.join(pos1_str)
    pos2_str = ' '.join(pos2_str)

    

    # grp1_sig = grp1_prot+':'+' '.join([str(i) for i  in res1])
    # grp2_sig = grp2_prot+':'+' '.join([str(i) for i  in res2])

    grp1_sig = grp1_prot+':' + pos1_str
    grp2_sig = grp2_prot+':' + pos2_str 
    

    
    if grp1_sig in sig2name:
        grp1_name = sig2name[grp1_sig]
    else:
        # create a new name
        grp1_name = grp1_prot+'_'+ str(grp_counts[grp1_prot])
        grp_counts[grp1_prot]+=1        
        sig2name[grp1_sig]=grp1_name
    
    if grp2_sig in sig2name:
        grp2_name = sig2name[grp2_sig]
    else:
        # create a new name
        grp2_name = grp2_prot+'_'+ str(grp_counts[grp2_prot])
        grp_counts[grp2_prot]+=1
        sig2name[grp2_sig]=grp2_name



        

    # print(  grp1[0]+"_"+ str(grp_count[grp1[0]]), grp2[0]+"_" + str(grp_count[grp2[0]])  )    

    # groups_dat_entries.append(f'group {grp1_name} id {pos1_str}')
    # groups_dat_entries.append(f'group {grp2_name} id {pos2_str}')

    # groups_dat_entries.append(f'group {grp1_name} id {res1_str}')
    # groups_dat_entries.append(f'group {grp2_name} id {res2_str}')

    constraint = f"fix  {gc} {grp1_name} spring couple {grp2_name} 0.01 0 0 0 30 #contraints from crosslinking"
    # print(constraint)
    input_file_entries.append(constraint)
    # groups_list.append([grp1_name, grp2_name, res1, res2, constraint])



    gc+=1

    
print("\n".join(input_file_entries))
print("\n")

name2_atoms = {v:k.split(':')[1] for k,v in sig2name.items()}
for k,v in name2_atoms.items():
    print('group', k, 'id', v)