# Configuration Templates

This directory contains template configuration files for various HADDOCK docking workflows.

## Files

- **`haddock_docking_template.cfg`** - Template configuration file for protein-protein docking with cross-linking restraints
  - Contains default parameters for all docking stages (rigidbody, flexref, emref)
  - Includes placeholders for molecule paths and restraint files
  - Used as a base template for generating specific docking configurations

## Usage

Copy and modify these template files for your specific docking jobs. The template contains standard parameters that work well for most protein-protein docking scenarios.

Example:
```bash
cp templates/haddock_docking_template.cfg my_docking_job.cfg
# Edit my_docking_job.cfg with your specific file paths and parameters
```