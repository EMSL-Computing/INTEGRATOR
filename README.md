# EMSL 60699 - iTops 


## Installation

`pip install -e .`

## Creating Haddock input files

`
from itops.haddock.utils_run import HaddockRun
`

Specify the following parameters.
```
DATA_DIR='docking-protein-protein/data'
SUBUNIT_DIR='./SUBUNITS/'
cl_path='./cross_linking_data.csv'
subunit_config_path='subunits.yaml'

A  = ['Arp8', 'Act']
B =  'Arp4'
prev_rundir = 'docking-protein-protein/Arp8_Act'
```
