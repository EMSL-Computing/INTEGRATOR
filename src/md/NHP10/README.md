

1. Copy the docked structure from the corresponding Haddock directory.
2. Add the chain labels for each constituent protein
3. Renumber the residues
4. Save the structure after 1-3 as protein_name.pdb
5. run prep.sh using protein_name.pdb
6. Make other neccessary changes to the .in file
    - Comment out SSWeight
    - Edit [Fragment_Memory_Table] section
    - Add memory file to fix_backbone_data.coeff
    - Add electrostatics
    - Add group fixes to .in
    - Add groups to groups.dat