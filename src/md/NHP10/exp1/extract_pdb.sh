source /etc/profile.d/modules.sh 
module load python/3.8.1 gcc/11.4.1
source ~/bio/bin/activate

python /msc/tahoma/apps/lammps/awsemmd/tools/results_analysis_tools/BuildAllAtomsFromLammps.py dump.lammpstrj NHP10_full.pdb NHP10.seq -1
python /msc/tahoma/apps/lammps/awsemmd/tools/results_analysis_tools/BuildAllAtomsFromLammps.py dump.lammpstrj NHP10_first.pdb NHP10.seq 0

tail -6344 NHP10_full.pdb > NHP10_full_last.pdb
sed '0,/END/s//REMARK/' NHP10_full_last.pdb > NHP10_last.pdb

