import pandas as pd
import numpy as np
from collections import defaultdict
import numpy as np
from itertools import combinations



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

def get_gro_file_resnum(i):
    return 3*i-2


if __name__ == "__main__":


    res_nums_A={'Nhp10':203, 'Ies3':250, 'Ies1':692, 'Ies5':125}

    o2n_A = renumber_A_proteins(res_nums_A)

    df1 = pd.read_excel('../cross-linking-data/1-s2.0-S0092867413010106-mmc1.xlsx', skiprows=1)
    df2 = pd.read_excel('../cross-linking-data/1-s2.0-S0092867413010106-mmc2.xlsx', skiprows=1)

    df1 = df1[['Protein1',	'Protein2',	'Pos1',	'Pos2']]
    df2 = df2[['Protein1',	'Protein2',	'Pos1',	'Pos2']]

    df1.Protein1.unique()
    df1.Protein2.unique()

    dfc = pd.concat([df1,df2], axis=0)


    d=[]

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

    d2['Pos1_res'] = d2['Pos1']
    d2['Pos2_res'] = d2['Pos2']


    d2.Pos1 = d2.Pos1.apply(get_gro_file_resnum)
    d2.Pos2 = d2.Pos2.apply(get_gro_file_resnum)
    d2.reset_index(drop=True, inplace=True)



    sig2name = defaultdict()
    grp_counts = defaultdict()
    groups_list=[]

    prots = list(set(d2[['Protein1', 'Protein2']].values.ravel()))
    for n in list(set(prots)):
        grp_counts[n] = 0


    k = 0
    gc = 4
    groups_dat_entries = []
    input_file_entries = [] 
    for i in d2.index:
        prt1 = d2.loc[i, 'Protein1']
        prt2 = d2.loc[i, 'Protein2']
        
        pos1 = d2.loc[i, 'Pos1']
        pos2 = d2.loc[i, 'Pos2']

        # grp1_name = prt1+'_'+str(i)
        # grp2_name = prt2+'_'+str(i)


        grp1_sig = prt1+':' + str(pos1)
        grp2_sig = prt2+':' + str(pos2) 
        

        if grp1_sig in sig2name:
            grp1_name = sig2name[grp1_sig]
        else:
            # create a new name
            grp1_name = prt1+'_'+ str(grp_counts[prt1])
            grp_counts[prt1]+=1        
            sig2name[grp1_sig]=grp1_name
        
        if grp2_sig in sig2name:
            grp2_name = sig2name[grp2_sig]
        else:
            # create a new name
            grp2_name = prt2+'_'+ str(grp_counts[prt2])
            grp_counts[prt2]+=1
            sig2name[grp2_sig]=grp2_name
            
        # print(grp1_name, grp2_name)

        # print(f'group {grp1_name} id {pos1} \n')
        # print(f'group {grp2_name} id {pos2} \n')
        # groups_dat_entries.append(f'group {grp1_name} id {pos1}')
        # groups_dat_entries.append(f'group {grp2_name} id {pos2}')

        constraint = f"fix  {gc} {grp1_name} spring couple {grp2_name} 0.01 0 0 0 30 #contraints from crosslinking"
        input_file_entries.append(constraint)
        groups_list.append([grp1_name, grp2_name, constraint])
        gc+=1

        # print(constraint)
        # break


    # [print(i) for i in groups_dat_entries]

    [print(i) for i in input_file_entries]


    # print(sig2name)


    for k,v in sig2name.items():
        print('group',  v, 'id',  k.split(':')[1])