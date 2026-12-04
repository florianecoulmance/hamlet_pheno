# by: Floriane Coulmance: 20/04/2026
#
# PURPOSE
# Generate supplementary figures (Figs. S16–S20) showing
# NewHybrids results for each sampling location.
# The script loads species metadata and NewHybrids results,
# then generates and saves one figure per location.
#
# USAGE
# Run through the project workflow or directly with:
#   Rscript FigS17-21.R <base_dir> <fig_dir>
#___________________________________________________________________


# Start with a clean R environment
rm(list = ls())


# Load the project-specific helper functions and the packages used
# for genotype processing, statistical analyses and figure assembly.
# The helper functions are sourced relative to the working directory.
# new libraries
source("../scripts/R/helper_functions.R")
library(tidyverse)
library(stringr)
library(patchwork)
library(ggtext)
library(paletteer)
library(prismatic)
library(ggthemes)
library(cowplot)
library(png)
library(dplyr)
library(ggplot2)
library(ggnewscale)


# ############################
# CONFIG
# ############################
# Define the project directories and input files used throughout the
# analysis. Update base_dir if the project is moved to another location.

# ============================================================
# Read command-line options. get_arg() is defined in helper_functions.R.
# Arguments allow the same script to run on different machines/directories
# without editing the paths throughout the script.
# ============================================================
# Parse command line arguments from Snakemake
# ============================================================
args <- commandArgs(trailingOnly = TRUE)

# ============================================================
# Input/output locations:
# - base_dir:          project root directory
# - fig_dir:           destination for the generated figures
# - logos_path:         species logos used in plots
# - spec_colors:        species metadata and colour definitions
# ============================================================
# Paths passed from Snakemake
# ============================================================
base_dir        <- args[1]
fig_dir         <- args[2]
logos_path      <- get_arg("--logos_path", file.path(base_dir, "metadata/logos_hamlet"))
spec_colors     <- get_arg("--spec_colors", file.path(base_dir, "metadata/species_colors.tsv"))


# Create the output directory if it does not already exist
dir.create(fig_dir, recursive = TRUE, showWarnings = FALSE)


# ############################
# LOAD METADATA
# ############################
# Load species colours and associate the corresponding logos
species_info <- add_species_logos(spec_colors, logos_path)
# head(species_info)


# ############################
# LOAD NEWHYBRID RESULTS
# ############################
# Identify NewHybrids result files within the project directory
paths <- get_nh_result_paths(base_dir)
# print(paths)

# Read individual result files and combine them into one data frame
data <- map_dfr(paths, read_pofz)
# print(data)



# ############################
# SPLIT RESULTS AND PLOT BY LOCATION
# ############################
# Split the results by sampling location and generate the corresponding plots
plots <- data %>%
  split(.$loc) %>%
  map(~ {
    if (nrow(.x) == 0) return(NULL)
    plot_location(.x, species_info)
  }) %>%
  compact()   # removes NULLs


# Save each location plot as a separate .png figure
# Figure numbers are assigned sequentially, starting at Fig. S17
purrr::iwalk(seq_along(plots), function(i, ...) {

  loc <- names(plots)[i]

  ggsave(
    filename = file.path(
      fig_dir,
      paste0("FigS", 16 + i, "_newHybrids_", loc, ".png")
    ),
    plot = plots[[i]],
    height = 25,
    width = 20,
    dpi = 600
  )
})