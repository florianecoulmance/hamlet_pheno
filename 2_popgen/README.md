# Population genetics pipeline

This folder contains the pipeline used to analyse hamlets genomically and later integrate phenotypic and genomic estimates together in the hypercube and correlation plots. The workflow includes population genetic analyses to investigate genetic differentiation and population structure across species and geographic locations, identification of hybrid and backcrossed individuals, Linkage Disequilibrium between colour pattern loci and genome-wide.

## Main steps

The workflow consists of the population genetics analyses implemented in the scripts and workflows contained in this folder. These include:

1. **Population genetic analyses:** Processes the genomic data and calculates population genetic statistics, including measures of genetic differentiation (e.g. FST).
2. **Genome-wide analyses:** Examines the distribution of population genetic statistics across the genome and identifies regions showing elevated genetic differentiation.
3. **Hybrid detection:** Uses NewHybrids to estimate individual hybrid class membership probabilities and investigate patterns of hybridisation between species.
4. **Linkage disequilibrium (LD) analyses:** Calculates and examines patterns of linkage disequilibrium across the genome and between colour pattern loci.
5. **Figure generation:** Generates plots and figures summarising population genetic patterns and genomic differentiation.

## Main inputs

- Genomic datasets and population genetic data
- Species and geographic location metadata (`metadata/`)
- Chromosome information and genomic annotations
- Population genetics, LD, NewHybrids and plotting scripts (`scripts/`)
- Configuration files and workflow definitions (e.g. `Snakefile`, where applicable)

## Main outputs

- Population genetic statistics and summary tables
- Genome-wide population genetic statistics
- NewHybrids individual hybrid class membership probabilities and assignment results
- Linkage disequilibrium estimates and associated plots
- Main and supplementary figures (`figures/`)

## Running the workflow

Before running the workflow, update the relevant directory paths and configuration parameters in the workflow files to point to the repository location and input datasets on your system. Ensure that the required software dependencies are installed and that all input files are available.

If the workflow is implemented using Snakemake, it can be executed using:

```bash
snakemake --snakefile Snakefile --cores 1
