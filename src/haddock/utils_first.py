import pandas as pd
import numpy as np
from collections import defaultdict
import os

# ((((Ino80:NHP10):Ies2):RVB12):ARP5):ARP8. 

# Please see that NHP10, ARP5, and ARP8 are modules. 

# NHP10 follows this order: ((Nhp10:Ies3):Ies1):Ies5; 
# ARP5 follows this order: Arp5:Ies6; 
# ARP8 follows this order: (((Arp8:Act):Arp4):Taf14):Ies4. 


# def get_cl_data():
        
#     df1 = pd.read_excel('../cross-linking/1-s2.0-S0092867413010106-mmc1.xlsx', skiprows=1)
#     df2 = pd.read_excel('../cross-linking/1-s2.0-S0092867413010106-mmc2.xlsx', skiprows=1)

#     df1 = df1[['Protein1',	'Protein2',	'Pos1',	'Pos2']]
#     df2 = df2[['Protein1',	'Protein2',	'Pos1',	'Pos2']]

#     df1.Protein1.unique()
#     df1.Protein2.unique()

#     return df1, df2


def create_tbl_data_internal(df, segid_map):

    res=[]
    df.reset_index(drop=True, inplace=True)
    if df.Protein1.unique()[0] == segid_map['A']:
        segid ='A'
    else:
        segid = 'B'
    for i in df.index:
        res1 = df.loc[i, 'Pos1']
        res2 = df.loc[i, 'Pos2']
        
        # print(f"assi (segid {segid} and resid {res1} and name CB) (segid {segid} and resid {res2} and name CB) 20.0 10.0 0.0")
        res.append(f"assign (segid {segid} and resid {res1} and name CB) (segid {segid} and resid {res2} and name CB) 20.0 10.0 0.0")
        # res.append()
    return res


def create_tbl_data_inter(df, segid_map):
    res=[]
    # df = ies3_nhp10.copy()
    df.reset_index(drop=True, inplace=True)
    
    if df.Protein1.unique()[0] == segid_map['A']:
        A_pos = 'Pos1'
        B_pos = 'Pos2'
    else:
        A_pos = 'Pos2'
        B_pos = 'Pos1'
    
    for i in df.index:
        res1 = df.loc[i, A_pos]
        res2 = df.loc[i, B_pos]
        
        # print(f"assi (segid A and resid {res1} and name CB) (segid B and resid {res2} and name CB) 20.0 10.0 0.0")
        res.append(f"assign (segid A and resid {res1} and name CB) (segid B and resid {res2} and name CB) 20.0 10.0 0.0")
    return res



def create_tbl(dfc, segid_map, DATA_DIR, JOB_NAME):
        

    # A_internal = dfc[ np.logical_and(dfc.Protein1 == segid_map['A'], dfc.Protein2 == segid_map['A'])  ]
    # B_internal = dfc[ np.logical_and(dfc.Protein1 == segid_map['B'], dfc.Protein2 == segid_map['B'])  ]

    A_B = dfc[ np.logical_and(dfc.Protein1 == segid_map['A'], dfc.Protein2==segid_map['B'])  ]
    B_A = dfc[ np.logical_and(dfc.Protein1 == segid_map['B'], dfc.Protein2==segid_map['A'])  ]


    # cl_internal = [A_internal, B_internal]
    cl_inter = [A_B, B_A]

    # create_tbl_data_internal(nhp10_internal, 'A')

    # res_full = []
    with open(f'{DATA_DIR}/restraints_filtered_{JOB_NAME}.tbl', 'w') as f:

        # internal connections
        # for cl_data in cl_internal:
        #     res = create_tbl_data_internal(cl_data, segid_map)
        
        #     for line in res:
        #         f.write(f"{line}\n")

        for cl_data in cl_inter:
            if cl_data.shape[0] ==0:
                continue
            res = create_tbl_data_inter(cl_data, segid_map)
        
            for line in res:
                f.write(f"{line}\n")

