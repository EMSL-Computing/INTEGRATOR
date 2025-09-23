import subprocess
import os

class InputFiles:
    def __init__(self, pdb_path, job_name, subunit_dir, res_dict):

        self.current_directory = os.getcwd()
        # self.exp_dir = exp_dir
        self.pdb_path = pdb_path
        self.job_name = job_name
        self.subunit_dir = subunit_dir
        self.res_dict = res_dict

        current_file_path = os.path.abspath(__file__)
        current_dir = os.path.dirname(current_file_path)


        os.makedirs(job_name+'/Memory', exist_ok=True)

        # set this as an env variable
        # self.AWSEM_PARAM_DIR =  'awsemmd_parameters'
        # os.environ['AWSEM_PARAM_DIR'] = '/Users/pana982/itops/emsl-60699-itops/itops/md/awsemmd_parameters'
        os.environ['AWSEM_PARAM_DIR'] = os.path.join(current_dir,'awsemmd_parameters')
        self.AWSEM_PARAM_DIR = os.environ.get("AWSEM_PARAM_DIR")

        # have to set these environmental variables
        # os.environ['AWSEM_TOOLS_DIR'] = '/Users/pana982/itops/emsl-60699-itops/itops/md/awsemmd_tools'
        os.environ['AWSEM_TOOLS_DIR'] = os.path.join(current_dir,'awsemmd_tools')
        self.AWSEM_TOOLS_DIR = os.environ.get("AWSEM_TOOLS_DIR")


    def create_main_input_file(self):

        subprocess.run(f'cp {self.pdb_path} {self.job_name}/{self.job_name}_A.pdb', shell=True)
        subprocess.run(f'cp {self.AWSEM_PARAM_DIR}/* {self.job_name}/', shell=True)

        subprocess.run(f'pdb_reres -1 {self.job_name}/{self.job_name}_A.pdb > {self.job_name}/{self.job_name}_A_RN.pdb', shell=True)
        subprocess.run(f'pdb_reatom {self.job_name}/{self.job_name}_A_RN.pdb > {self.job_name}/{self.job_name}.pdb', shell=True)


        os.chdir(self.job_name)
        subprocess.run(f'{self.AWSEM_TOOLS_DIR}/PdbCoords2Lammps.sh {self.job_name} {self.job_name}', shell=True)
        subprocess.run(f'python {self.AWSEM_TOOLS_DIR}/Pdb2Gro.py {self.job_name} Memory/{self.job_name}.gro', shell=True)

        for subunit in self.res_dict.keys():
            subprocess.run(f'python {self.AWSEM_TOOLS_DIR}/Pdb2Gro.py {self.subunit_dir}/{subunit} Memory/{subunit}.gro', shell=True)

        subprocess.run(f'python {self.AWSEM_TOOLS_DIR}/add_charges.py data.{self.job_name} {self.job_name}.seq', shell=True)
        # subprocess.run("cat data.charged |awk '{if($5==1.0) print$1}' | paste -s -d ' ' > posit.txt", shell=True)



        output_fields = []
        with open('data.charged', 'r') as infile:
            for line in infile:
                parts = line.split()
                if len(parts) >= 5 and parts[4] == '1.0':
                    output_fields.append(parts[0])

        with open('posit.txt', 'w') as outfile:
            outfile.write(' '.join(output_fields))


        output_fields = []
        with open('data.charged', 'r') as infile:
            for line in infile:
                parts = line.split()
                if len(parts) >= 5 and parts[4] == '-1.0':
                    output_fields.append(parts[0])

        with open('negat.txt', 'w') as outfile:
            outfile.write(' '.join(output_fields))
            

        # Append negative group
        with open('negat.txt', 'r') as negat, open('groups.dat', 'a') as groups:
            group_line = 'group       negative_atoms id '
            atom_ids = negat.read().strip()  # Remove any leading/trailing whitespace
            groups.write(group_line + atom_ids + '\n')

        # Append a blank line
        with open('groups.dat', 'a') as groups:
            groups.write('\n')

        # Append positive group
        with open('posit.txt', 'r') as posit, open('groups.dat', 'a') as groups:
            group_line = 'group       positive_atoms id '
            atom_ids = posit.read().strip()
            groups.write(group_line + atom_ids + '\n')


        os.chdir(self.current_directory)


        # subprocess.run("cat data.charged | awk '{if($5==1.0) print$1}' | paste -s -d ' ' > posit.txt", shell=True, check=True)
        # subprocess.run("cat data.charged |awk '{if($5==-1.0) print$1}' | paste -s -d ' ' > negat.txt", shell=True)

        # python add_charges.py data.${pdb_name} ${pdb_name}.seq
        # cat data.charged |awk '{if($5==1.0) print$1}' | paste -s -d ' ' > posit.txt
        # cat data.charged |awk '{if($5==-1.0) print$1}' | paste -s -d ' ' > negat.txt


