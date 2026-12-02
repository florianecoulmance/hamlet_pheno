This repository contains data and code used for the manuscript titled **"Phenotypic divergence, genetic differentiation and reproductive isolation: insights from the  hamlets"** by Coulmance, et al.. Larger datasets are available in the accompanying folders: **Dryad repository** [DOI 10.5061/dryad.gxd2547z7](https://doi.org/10.5061/dryad.gxd2547z7) for VCF files and **Pangea repository** [doi.pangaea.de/10.1594/PANGAEA.974433]([doi.pangaea.de/10.1594/PANGAEA.974433](https://doi.pangaea.de/10.1594/PANGAEA.974433). The raw sequencing data can be found at the [European Nucleotide Archive](https://www.ebi.ac.uk/ena/browser/home) under the project accession numbers PRJEB75494, PRJEB74501, and PRJEB76552.

## Repository Structure

The repository is organized as follows:

```plaintext
.
├── 1_phenotyping    # Snakemake workflow and outputs for colour pattern analyses
├── 2_popgen         # Snakemake workflow and outputs for genetic analysis
├── figures          # Figures
├── images           # Pre-processed fish images used for colour pattern analyses
├── metadata         # Metadata, including sample information
└── scripts          # Helper and plotting scripts
```

### Code Language and File Extensions

Scripts in this repository use the following programming languages, as indicated by the file extensions:
- `.sh`  : Shell script
- `.py`  : Python
- `.R`   : R

## Image Processing

The `images/` folder contains the pre-processed images used for the phenotypic analyses. These images are therefore not raw photographs. They have already undergone the colour correction and alignment steps described in Methods 2.a.ii of the manuscript, following [Coulmance et al. (2024)](https://onlinelibrary.wiley.com/doi/abs/10.1111/mec.17047). These pre-processed images serve as input for the colour pattern pipeline (`1_phenotyping/`).

## Usage Notes

This repository serves to document the **parameters and procedures** used in the analyses presented in the paper. However, re-running the code may not be straightforward for users on different systems, due to the following reasons: 
1. **Paths**: Most file paths are system-specific and if you work on a different system you might have to change paths for Snakemake workflows.
2. **Dataset and File Names**: Some dataset and file names have changed over the course of the project, and occasionally older names may still appear in some scripts, especially for VCF files.
3. **Prerequisite Files**: Providing prerequisite files may have been overlooked in individual cases. Please contact the corresponding author to request any missing files.


## Acknowledgments

If you encounter any issues or require additional information about the dataset or code, please contact the corresponding author (floriane.coulmance@unil.ch).
