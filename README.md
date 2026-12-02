# README – Code and data package

This repository contains data and code used for the manuscript titled **"Phenotypic divergence, genetic differentiation and reproductive isolation: insights from the  hamlets"** by Coulmance, et al.. Larger datasets are available in the accompanying folders: **Dryad repository** [DOI 10.5061/dryad.gxd2547z7](https://doi.org/10.5061/dryad.gxd2547z7) for VCF files and **Pangea repository** [doi.pangaea.de/10.1594/PANGAEA.974433]([doi.pangaea.de/10.1594/PANGAEA.974433](https://doi.pangaea.de/10.1594/PANGAEA.974433). The raw sequencing data can be found at the [European Nucleotide Archive](https://www.ebi.ac.uk/ena/browser/home) under the project accession numbers PRJEB75494, PRJEB74501, and PRJEB76552.

## Repository Structure

The repository is organized as follows:

```plaintext
.
├── 1_phenotyping    # Snakemake workflow and outputs for colour pattern analyses
├── 2_popgen         # Snakemake workflow and outputs for genetic analysis
├── data             # Data
├── figures          # Figures
├── metadata         # Metadata, including sample information
└── scripts          # Helper and plotting scripts

### Code Language and File Extensions

Scripts in this repository use the following programming languages, as indicated by the file extensions:
- `.sh`  : Shell script
- `.py`  : Python
- `.R`   : R

## Usage Notes

This repository serves to document the **parameters and procedures** used in the analyses presented in the paper. However, re-running the code may not be straightforward for users on different systems, due to the following reasons:

- The code was developed over several years by different authors and executed on various systems.
- Code blocks were often run as **sequential Slurm scripts** with manual checks between steps, and were not designed to work as continuously automated workflows.

## Acknowledgments

If you encounter any issues or require additional information about the dataset or code, please contact the corresponding author (floriane.coulmance@unil.ch).
