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


class Groups:

    def __init__(self, cl_data_path, res_dict):

        self.cross_links = pd.read_csv(cl_data_path)
        # res_nums_A={'Arp8':881, 'Act':375, 'Arp4':489, 'Taf14':244, 'Ies4':116}
        # res_nums_A = res_dict
        self.o2n_A = renumber_A_proteins(res_dict)


    def create_groups(self):
            
        d=[]

        for c in list(combinations(list(self.o2n_A.keys()), 2)):
            prt1, prt2 = c
            
            d_1 = self.cross_links[np.logical_and(self.cross_links.Protein1 == prt1, self.cross_links.Protein2 == prt2)]
            d_2 = self.cross_links[np.logical_and(self.cross_links.Protein1 == prt2, self.cross_links.Protein2 == prt1)]

            d.append(d_1)
            d.append(d_2)

        d2 = pd.concat(d, axis=0)
        d2 = d2.drop_duplicates()
        d2.reset_index(drop=True, inplace=True)


        for i in d2.index:
            p1 = d2.loc[i, 'Protein1']
            p2 = d2.loc[i, 'Protein2']
            # if p1 == 'Ies3':
            d2.loc[i, 'Pos1'] = self.o2n_A[p1][d2.loc[i, 'Pos1']]
            # if p2 == 'Ies3':
            d2.loc[i, 'Pos2'] = self.o2n_A[p2][d2.loc[i, 'Pos2']]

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
                

            constraint = f"fix  {gc} {grp1_name} spring couple {grp2_name} 0.01 0 0 0 30 #contraints from crosslinking"
            input_file_entries.append(constraint)
            groups_list.append([grp1_name, grp2_name, constraint])
            gc+=1


        # [print(i) for i in input_file_entries]
        with open("cross_link_entries.txt", "w") as file:
            for entry in input_file_entries:
                file.write(entry + "\n")

        # groups.dat file entries
        with open("groups_file_entries.txt", "w") as file:
            for k,v in sig2name.items():
                # print('group',  v, 'id',  k.split(':')[1])
                entry = f"group {v} id  {k.split(':')[1]}"
                file.write(entry + "\n")
