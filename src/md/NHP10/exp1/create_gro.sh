source /etc/profile.d/modules.sh 
module load python/3.8.1 gcc/11.4.1
source ~/bio/bin/activate

cp ../../SUBUNITS/Nhp10.pdb .
cp ../../SUBUNITS/Ies3.pdb .
cp ../../SUBUNITS/Ies1.pdb .
cp ../../SUBUNITS/Ies5.pdb .
python /msc/tahoma/apps/lammps/awsemmd/tools/frag_mem_tools/Pdb2Gro.py NHP10 Memory/NHP10.gro 
python /msc/tahoma/apps/lammps/awsemmd/tools/frag_mem_tools/Pdb2Gro.py Nhp10 Memory/Nhp10.gro 
python /msc/tahoma/apps/lammps/awsemmd/tools/frag_mem_tools/Pdb2Gro.py Ies3 Memory/Ies3.gro 
python /msc/tahoma/apps/lammps/awsemmd/tools/frag_mem_tools/Pdb2Gro.py Ies1 Memory/Ies1.gro 
python /msc/tahoma/apps/lammps/awsemmd/tools/frag_mem_tools/Pdb2Gro.py Ies5 Memory/Ies5.gro 

# cp *.gro Memory/