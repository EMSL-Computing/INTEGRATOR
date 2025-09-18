#!/usr/bin/env python3
"""
Case 1: Docking 2 protein structures

This script demonstrates how to dock two individual protein structures
where there is no previous run directory (first docking job).
"""

from itops.haddock.utils_run import HaddockRun

def main():
    # Configuration
    DATA_DIR = 'docking-protein-protein/data'
    SUBUNIT_DIR = './SUBUNITS/'
    cl_path = './cross_linking_data.csv'
    subunit_config_path = 'subunits.yaml'
    
    # Define proteins to dock
    A = ['Arp8']  # First protein
    B = 'Act'     # Second protein
    
    # Create HaddockRun instance
    run = HaddockRun(DATA_DIR, SUBUNIT_DIR, cl_path, subunit_config_path)
    
    # Create docking input with no previous run directory (None)
    run.create_docking_input(A, B, None)
    
    print(f"Successfully created docking input for {A[0]} and {B}")

if __name__ == "__main__":
    main()