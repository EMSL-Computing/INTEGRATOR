# !/bin/bash


# find . ! -name 'prep.sh' -type f -exec rm -f {} +
source /etc/profile.d/modules.sh 
module load python/3.8.1 gcc/11.4.1
source ~/bio/bin/activate

#==========================
# get the pdb from the haddock directory
pdb_name="NHP10"
# cp ../../../haddock/NHP10/docking-protein-protein/Nhp10_Ies3_Ies1_Ies5/7_seletopclusts/cluster_1_model_1.pdb ${pdb_name}_A.pdb
# cp -r ../AWSEM_NHP10_M_elect-stat/Memory .
#==========================

#==========================
# get awsem parameters
cp /msc/tahoma/apps/lammps/awsemmd/parameters/* . 
#==========================


#==========================
# rename chains
# pdb_reres -1 ${pdb_name}_A.pdb > ${pdb_name}_A_RN.pdb
# pdb_reatom ${pdb_name}_A_RN.pdb > ${pdb_name}.pdb 
#==========================

/msc/tahoma/apps/lammps/awsemmd/tools/create_project_tools/PdbCoords2Lammps.sh ${pdb_name} ${pdb_name}



# convert sustituent .pdb to .gro
# Create a memory file

# create groups.dat

# # run add_charges.py
# cp ../add_charges.py .
# python add_charges.py data.${pdb_name} ${pdb_name}.seq
# cat data.charged |awk '{if($5==1.0) print$1}' | paste -s -d ' ' > posit.txt
# cat data.charged |awk '{if($5==-1.0) print$1}' | paste -s -d ' ' > negat.txt

# echo -n "group       negative_atoms id " | cat - negat.txt >> groups.dat
# echo " " >>  groups.dat
# echo -n "group       positive_atoms id " | cat - posit.txt >> groups.dat
# # run add_charges.py

# #----------------------------------



# python /msc/tahoma/apps/lammps/awsemmd/tools/frag_mem_tools/Pdb2Gro.py ${pdb_name} ${pdb_name}.gro 
#
# cp ../AWSEM_NHP10_M_elect-stat/fix_backbone_coeff.data .
# cp ../AWSEM_NHP10_M_elect-stat/groups.dat .
# cp ../AWSEM_NHP10_M_elect-stat/nhp10_i3_i1_i5_inoN.in .
# cp ../AWSEM_NHP10_M_elect-stat/NHP10_INO80N.mem .



# # create data.charged 
cp ../add_charges.py .
python add_charges.py data.${pdb_name} ${pdb_name}.seq
cat data.charged |awk '{if($5==1.0) print$1}' | paste -s -d ' ' > posit.txt
cat data.charged |awk '{if($5==-1.0) print$1}' | paste -s -d ' ' > negat.txt

# # echo "|||| copy and paste the content in posit.txt and negat.txt in groups.data |||||"
# awk '!/negative_atom/' groups.dat > temp && mv temp groups.dat
# awk '!/positive_atoms/' groups.dat > temp && mv temp groups.dat


# sed -i '$ d' groups.dat
# sed -i '$ d' groups.dat

echo -n "group       negative_atoms id " | cat - negat.txt >> groups.dat
echo " " >>  groups.dat
echo -n "group       positive_atoms id " | cat - posit.txt >> groups.dat

echo "|||| Comment SSWeight |||||"
echo "|||| Edit [Fragment_Memory_Table] section |||||"

echo "|||| Add memory file to fix_backbone_data.coeff |||||"
echo "|||| Add electrostatics |||||"
echo "|||| Add group fixes to .in |||||"
echo "|||| Add groups to groups.dat |||||"


# echo "
# |||| addd these to the .in file 
# neighbor        24 bin
# fix             10 all balance 100 1.05 shift xyz 50 1.05
# "
# echo "
# |||| add the following lines to data.charged, line 15-17 ||||
#  -135.48699951 107.34500122 xlo xhi 
#  -98.62400055 65.99700165 ylo yhi 
#  -74.72299957 69.65100098 zlo zhi
# "
# cp ../runp.job run.job

# /msc/tahoma/apps/lammps/lammps-24Jan24/src/lmp_tahoma_awsemmd_db2 -in nhp10_i3_i1_i5_inoN.in