
import argparse
from itops.md.create_input import InputFiles
from itops.md.groups import Groups
from itops.md.memory import Memory
import yaml

def main():
    parser = argparse.ArgumentParser(description="Create MD input files for simulation.")
    parser.add_argument('--pdb_path', type=str, required=True, help='Path to the PDB file')
    parser.add_argument('--job_name', type=str, required=True, help='Job name')
    parser.add_argument('--cl_data_path', type=str, default='assets/cross_linking_data.csv', help='Path to cross-linking data CSV')
    parser.add_argument('--subunit_dir', type=str, default='assets/SUBUNITS', help='Directory containing subunit PDB files')
    parser.add_argument('--res_dict', type=str, default=None, help='Residue dictionary as a string. If not provided, will load from subunits.yaml')

    args = parser.parse_args()


    # Load res_dict from argument or subunits.yaml
    if args.res_dict:
        import ast
        res_dict = ast.literal_eval(args.res_dict)
    else:
        with open('subunits.yaml', 'r') as f:
            res_dict = yaml.safe_load(f)['subunit_dict']

    inp_file_creator = InputFiles(args.pdb_path, args.job_name, args.subunit_dir, res_dict)
    inp_file_creator.create_main_input_file()

    grps = Groups(cl_data_path=args.cl_data_path, res_dict=res_dict)
    grps.create_groups()

    mem = Memory(protein_name=args.job_name,
                 cl_data_path=args.cl_data_path,
                 res_dict=res_dict,
                 subunit_dir=args.subunit_dir)
    mem.create_memory()

if __name__ == "__main__":
    main()
