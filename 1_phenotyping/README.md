# Phenotyping pipeline

This folder contains the Snakemake workflow used to analyse colour pattern variation from pre-processed (colour corrected and aligned) photographs of hamlets.

The workflow consists of two main steps:

1. **Phenotyping analysis:** Runs `phenotyping.py` on the image datasets specified in the Snakefile. PCA scores and explained variance are generated for each dataset.
2. **Figure generation:** Uses the resulting PCA outputs to generate the main and supplementary figures using `Fig1_S3-S7.R`.

## Main inputs

- Image datasets (`images/`)
- Image mask (`metadata/full_mask.tif`)
- Phenotyping and plotting scripts (`scripts/`)
- Species and geographic location metadata and colour palettes (`metadata/`)

## Main outputs

- PCA scores and explained variance (`1_phenotyping/pca/`)
- Heatmaps of pixel contribution to individual Principal Components variation (`1_phenotyping/heatmaps/`)
- Main and supplementary figures (`figures/`)

## Running the workflow

Before running the workflow, update `BASE_DIR` in the Snakefile to point to the repository location on your system. Ensure that the required Python and R dependencies are installed and that the input files are available.

The workflow can then be executed using Snakemake:

```bash
snakemake --snakefile Snakefile --cores 1
```

Note that the software module commands in the figure-generation rule are specific to the original HPC environment and may need to be adapted.
