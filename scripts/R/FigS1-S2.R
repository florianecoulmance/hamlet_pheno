# by: Floriane Coulmance: 07/11/2025
#
# PURPOSE:
# Generate supplementary Figures S1 and S2 showing the geographic
# distribution of phenotypic and genotypic sampling across species
# and sampling locations.
#
# FIGURE S1: Phenotypic sampling overview.
# FIGURE S2: Genotypic sampling overview.
#
# USAGE:
# Rscript FigS1-S2.R
#
# INPUTS:
# - Species colour information and logos.
# - Geographic location colour information.
# - Phenotypic metadata (.csv file).
# - Genotypic sample names (.txt file).
#
# OUTPUTS:
# - FigS1_pSampling.png
# - FigS2_gSampling.png
#___________________________________________________________________


# Start with a clean R environment.
rm(list = ls())


# Load the helper functions used throughout this script, followed by the
# packages required for data manipulation and plotting.
# Helper functions are sourced relative to the working directory. If running
# this script manually, make sure the working directory makes this path valid.
source("../scripts/R/helper_functions.R")
library(dplyr)
library(data.table)
library(tidyverse)
library(grid)
library(janitor)
library(ggplot2)
library(forcats)
library(readr)
library(ggtext)
library(purrr)
library(reshape2)
library(tidyr)
library(ggmap)
library(scatterpie)
library(ggpubr)
library(png)
library(ggimage)


# ############################
# CONFIG
# ############################
# The paths below can be supplied by Snakemake as command-line arguments.
# Defaults are provided for running the script manually from the project
# directory. If your repository has a different layout, update these defaults
# or pass the corresponding command-line arguments.

# ============================================================
# Read command-line options. get_arg() is defined in helper_functions.R.
# Arguments allow the same script to run on different machines/directories
# without editing the paths throughout the script.
# ============================================================
args <- commandArgs(trailingOnly = TRUE)

# ============================================================
# Input/output locations:
# - figure_path:     destination for the final figure PNG files
# - logos_path:      species logos used in plot legends
# - spec_colors:     species metadata and colour definitions
# - geo_colors:      location metadata and colour definitions
# - pheno_meta       phenotypic samples metadata (.csv file).
# - geno_names       genotypic sample names (.txt file).
# ============================================================
base_path      <- get_arg("--base_path", ".")
figure_path     <- get_arg("--figure_path", file.path(base_path, "figures"))
logos_path      <- get_arg("--logos_path", file.path(base_path, "metadata/logos_hamlet"))
spec_colors     <- get_arg("--spec_colors", file.path(base_path, "metadata/species_colors.tsv"))
geo_colors      <- get_arg("--geo_colors", file.path(base_path, "metadata/locations_colors.tsv"))
pheno_meta      <- get_arg("--pheno_meta", file.path(base_path, "metadata/pheno_metadata.csv"))
geno_names      <- get_arg("--geno_names", file.path(base_path, "metadata/geno_names.txt"))

# ============================================================
# Print the resolved paths. This is useful for checking that Snakemake (or
# a manual run) is pointing to the expected input and output directories.
# ============================================================
cat("---- CONFIG ----\n")
cat("base_path:      ", base_path, "\n")
cat("figure_path:    ", figure_path, "\n")
cat("logos_path:     ", logos_path, "\n")
cat("spec_colors:    ", spec_colors, "\n")
cat("geo_colors:     ", geo_colors, "\n")
cat("pheno_meta:     ", pheno_meta, "\n")
cat("geno_names:     ", geno_names, "\n")
cat("-----------------\n")


# ############################
# LOAD METADATA
# ############################
# Read species information and associate each species with its logo.
# The location table supplies location names/colours for plotting.
species_info <- add_species_logos(spec_colors, logos_path)
head(species_info)
geo_table <- read.delim(geo_colors, sep="\t", header=TRUE, stringsAsFactors = FALSE, check.names = FALSE)
head(geo_table)


# ############################
# PREPARE PHENOTYPIC DATA
# ############################
# Read phenotypic metadata and extract species and geographic location
# codes from sample labels. The extraction positions depend on the
# sample naming convention, so check these positions if sample names change.
pheno_dat <- read.csv(pheno_meta, header = TRUE) %>%
  mutate(
    geo = case_when(
      grepl("PL17_0", sample_label) ~ substr(sample_label, 12, 14),
      grepl("PL17_1", sample_label) ~ substr(sample_label, 12, 14),
      grepl("PL22", sample_label)   ~ substr(sample_label, 13, 15),
      grepl("PL17_65", sample_label) ~ substr(sample_label, 11, 13),
      grepl("PL17_84", sample_label) ~ substr(sample_label, 11, 13)
    ),
    spec = case_when(
      grepl("PL17_0", sample_label) ~ substr(sample_label, 9, 11),
      grepl("PL17_160", sample_label) ~ substr(sample_label, 12, 14),
      grepl("PL17_1", sample_label) ~ substr(sample_label, 9, 11),
      grepl("PL22", sample_label)   ~ substr(sample_label, 10, 12),
      grepl("PL17_65", sample_label) ~ substr(sample_label, 8, 10),
      grepl("PL17_84", sample_label) ~ substr(sample_label, 8, 10)
    )
  )


# ############################
# PREPARE GENOTYPIC DATA
# ############################
# Read genotypic sample names and extract the sample identifier, species
# code and geographic location code from each sample name.
# The extraction positions assume the existing genotypic sample naming
# convention:
# - SampleID: sample identifier.
# - spec: species code.
# - geo: geographic location code.
# The specified species codes are excluded from the genotypic dataset.
geno_dat <- read_lines(geno_names) %>%
  as_tibble() %>% 
  rename(Sample = value) %>%
  mutate(
    SampleID = str_sub(Sample, end = -7),
    spec = str_sub(Sample, -6, -4),
    geo = str_sub(Sample, -3, -1)
  ) %>%
  filter(!(spec %in% c("tor", "tab", "tig")))


# ############################
# DATASETS TO PROCESS
# ############################
# Each entry links a dataset identifier to its corresponding metadata
# and plotting parameters.
#
# data:
#   Phenotypic or genotypic dataset to process.
#
# label_col:
#   Column used to identify geographic locations in the plotting functions.
#
# radius_factor:
#   Scaling factor controlling the size of the pie charts on the maps.
#
# To change the datasets or map settings, update this list.
datasets <- list(
  pheno = list(data = pheno_dat, label_col = "Locations", radius_factor = 0.9),
  geno  = list(data = geno_dat, label_col = "Locations", radius_factor = 0.9)
)


# ############################
# GENERATE PLOTS
# ############################
# Loop through the phenotypic and genotypic datasets.
# For each dataset, generate:
# 1. A tally plot showing the number of samples per species and location.
# 2. A geographic map showing the sampling distribution using pie charts.

# Create a results list. Each dataset's plots are stored here and reused
# when assembling Figures S1 and S2.
results <- list()

for(name in names(datasets)) {

    #-----------------------------------
    # Get datasets and parameters
    #-----------------------------------
    dat <- datasets[[name]]$data
    label_col <- datasets[[name]]$label_col
    radius_factor <- datasets[[name]]$radius_factor

    #-----------------------------------
    # Plot tally
    #-----------------------------------
    tally <- plot_species_geo_overview(dat, species_info, geo_table)
    
    #-----------------------------------
    # Prepare data for geographic mapping
    #-----------------------------------
    dcast_dat <- make_summary_by_location(dat, geo_table, radius_factor)
    print(dcast_dat)

    #-----------------------------------
    # Plot sample map
    #-----------------------------------
    map <- plot_location_pies(
    data_table = dcast_dat,
    species_info = species_info,
    radius_factor = radius_factor
    )

    #-----------------------------------
    # Keep all outputs together under the dataset identifier. The final figure
    # sections retrieve the relevant plots from this list.
    #-----------------------------------
    results[[name]] <- list(
    p_tally = tally,
    p_map = map
  )
}



# ############################
# ASSEMBLE AND SAVE FIGURES
# ############################
# Combine the tally and map for each dataset.
# Each figure contains two panels:
# (a) Tally by species and location.
# (b) Map of sampling locations with pie charts indicating species sampled.
#
# Figure dimensions and resolution can be adjusted in the ggsave() calls.


########## FIGURE S1 ############
# Retrieve the phenotypic sampling overview tally and geographic map.
# Add panel labels (a) and (b), respectively.
pheno_t <- results[["pheno"]][["p_tally"]] %>% annotate_figure(., top = text_grob("(a)", color = "black", face = "bold", size = 30, x = unit(0, "lines"), vjust=0, hjust=0))
pheno_m <- results[["pheno"]][["p_map"]] %>% annotate_figure(., top = text_grob("(b)", color = "black", face = "bold", size = 30, x = unit(0, "lines"), vjust=0, hjust=0))

# Arrange both panels vertically and save the final figure.
# The heights argument controls the relative space allocated to each panel.
figureS1 <- ggarrange(NULL, pheno_t, pheno_m, ncol = 1, nrow = 3, heights = c(0.05, 14, 12))

ggsave(filename = file.path(figure_path, "FigS1_pSampling.png"),
  plot = figureS1,
  width = 18.5,    # A4 width in inches
  height = 24.5,  # A4 height in inches
  units = "in",
  dpi = 150,       # good quality but light (~1 MB)
  type = "cairo-png" # smoother text rendering, smaller file
)

########## FIGURE S2 ############
# Retrieve the genotypic sampling overview and geographic map.
# Add panel labels (a) and (b), respectively.
geno_t <- results[["geno"]][["p_tally"]] %>% annotate_figure(., top = text_grob("(a)", color = "black", face = "bold", size = 30, x = unit(0, "lines"), vjust=0, hjust=0))
geno_m <- results[["geno"]][["p_map"]] %>% annotate_figure(., top = text_grob("(b)", color = "black", face = "bold", size = 30, x = unit(0, "lines"), vjust=0, hjust=0))

figureS2 <- ggarrange(NULL, geno_t, geno_m, ncol = 1, nrow = 3, heights = c(0.05, 14, 12))
ggsave(filename = file.path(figure_path, "FigS2_gSampling.png"),
  plot = figureS2,
  width = 18.5,    # A4 width in inches
  height = 24.5,  # A4 height in inches
  units = "in",
  dpi = 150,       # good quality but light (~1 MB)
  type = "cairo-png" # smoother text rendering, smaller file
)