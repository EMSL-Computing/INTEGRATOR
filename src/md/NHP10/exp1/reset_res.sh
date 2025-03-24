source /etc/profile.d/modules.sh 
module load python/3.8.1 gcc/11.4.1
source ~/bio/bin/activate

pdb_name="NHP10"
cp ../../../haddock/NHP10/docking-protein-protein/Nhp10_Ies3_Ies1_Ies5/7_seletopclusts/cluster_1_model_1.pdb ${pdb_name}_A.pdb


pdb_reres -1 ${pdb_name}_A.pdb > ${pdb_name}_A_RN.pdb
pdb_reatom ${pdb_name}_A_RN.pdb > ${pdb_name}_A_RN2.pdb 