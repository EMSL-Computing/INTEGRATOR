# EMSL 60699 - iTops 


## Installation

`pip install -e .`

## Creating Haddock input files

An example notebook is given at scripts/create_haddock_inputs.ipynb

Import HaddockRun
`
from itops.haddock.utils_run import HaddockRun
`

Specify the following parameters.
```
DATA_DIR='docking-protein-protein/data'  # Data directory for Haddock input files.
SUBUNIT_DIR='./SUBUNITS/'   # Location where the input protein structures are saved.
cl_path='./cross_linking_data.csv'  # Location of the cross-links .csv file
subunit_config_path='subunits.yaml'  # Yaml file path containing information about the input protein structures.
                                     # see file scripts/subunits.yaml

A  = ['Arp8', 'Act']
B =  'Arp4'
prev_rundir = 'docking-protein-protein/Arp8_Act'
```
