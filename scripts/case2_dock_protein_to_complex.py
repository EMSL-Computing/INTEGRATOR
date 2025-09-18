#!/usr/bin/env python3
"""
Case 2: Docking a protein to a protein complex

This script demonstrates how to dock a single protein to an existing 
protein complex using results from a previous docking run.
"""

from itops.haddock.utils_run import HaddockRun

def main():
    # Configuration
    DATA_DIR = 'docking-protein-protein/data'
    SUBUNIT_DIR = './SUBUNITS/'
    cl_path = './cross_linking_data.csv'
    subunit_config_path = 'subunits.yaml'

    # Define proteins for docking
    A = ['Arp8', 'Act']  # Previously docked complex
    B = 'Arp4'           # Protein to be added to the complex
    prev_rundir = 'docking-protein-protein/Arp8_Act'  # Previous run directory

    # Create HaddockRun instance
    run = HaddockRun(DATA_DIR, SUBUNIT_DIR, cl_path, subunit_config_path)
    
    # Create docking input using previous run directory
    run.create_docking_input(A, B, prev_rundir)
    
    print(f"Successfully created docking input for adding {B} to complex {'+'.join(A)}")
    print(f"Using previous run directory: {prev_rundir}")

if __name__ == "__main__":
    main()