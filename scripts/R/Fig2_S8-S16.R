# by: Floriane Coulmance: 03/11/2025
# 
# PURPOSE
# Generate the main and supplementary figures for the genetic
# population-structure analyses.
# The script reads genotype matrices, sample metadata and
# statistical results, then creates PCA, linkage-disequilibrium
# (LD), FST, PERMANOVA and PERMDISP figures.
#
# USAGE
# Run through the project workflow or directly with:
#   Rscript Fig2_S8-S16.R
#
# The helper_functions.R file and all input files must be available
# in the directory structure defined in the CONFIG and ANALYSIS
# sections below.
#___________________________________________________________________


# Start with a clean R environment
rm(list = ls())


# Load the project-specific helper functions and the packages used
# for genotype processing, statistical analyses and figure assembly.
# The helper functions are sourced relative to the working directory.
# new libraries
source("../scripts/R/helper_functions.R")
library(smartsnp)
library(ggplot2)
library(stringi)
library(ggtext)
library(dplyr)
library(ggimage)
library(scales)
library(stringr)
library(ggpubr)
library(patchwork)
library(cowplot)
library(pairwiseAdonis)
library(tidyverse)
library(reshape2)
library(ggnewscale)
library(tibble)
library(png)
library(grid)
library(ggtree)
library(glue)
library(viridis)
library(scico)
library(data.table)
library(hierfstat)
library(SNPRelate)
library(genoscapeRtools)
library(gridExtra)
library(purrr)
library(forcats)
library(tidytext)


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
# - base_path:   project root directory
# - figure_path: destination for the generated figures
# - logos_path:  species logos used in plot legends
# - spec_colors: species metadata and colour definitions
# - geo_colors:  geographic metadata and colour definitions
# ============================================================
base_path      <- get_arg("--base_path", ".")
figure_path     <- get_arg("--figure_path", file.path(base_path, "figures"))
logos_path      <- get_arg("--logos_path", file.path(base_path, "metadata/logos_hamlet"))
spec_colors     <- get_arg("--spec_colors", file.path(base_path, "metadata/species_colors.tsv"))
geo_colors      <- get_arg("--geo_colors", file.path(base_path, "metadata/locations_colors.tsv"))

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
cat("-----------------\n")


# ############################
# LOAD METADATA
# ############################
# Read species information and associate each species with its colour and logo.
# The location table supplies location names/colours for plotting.
species_info <- add_species_logos(spec_colors, logos_path)
# head(species_info)
geo_table <- read.delim(geo_colors, sep="\t", header=TRUE, stringsAsFactors = FALSE, check.names = FALSE)
# head(geo_table)

# ############################
# DATASETS TO PROCESS
# ############################
# Define the datasets to process. Each identifier corresponds to
# a location, the combined dataset, or a species-level dataset.
#
# dir:
#   Subdirectory containing the genotype matrix and sample metadata:
#   "byLOC" for location-level datasets, "byALL" for combined
#   datasets, and "bySPC" for species-level datasets.
#
# colors:
#   "species" colours samples by species;
#   "location" colours samples by geographic location.
#
# To add or remove a dataset, update this list and ensure that its
# genotype matrix, sample file and PERMANOVA/PERMDISP results exist.
dataset <- list(
    arc = list(dir = "byLOC", colors = "species"),
    bar = list(dir = "byLOC", colors = "species"),
    bel = list(dir = "byLOC", colors = "species"),
    boc = list(dir = "byLOC", colors = "species"),
    flk = list(dir = "byLOC", colors = "species"),
    gun = list(dir = "byLOC", colors = "species"),
    hon = list(dir = "byLOC", colors = "species"),
    liz = list(dir = "byLOC", colors = "species"),
    pri = list(dir = "byLOC", colors = "species"),
    qui = list(dir = "byLOC", colors = "species"),
    all_s = list(dir = "byALL", colors = "species"),
    all_l = list(dir = "byALL", colors = "location"),
    abe = list(dir = "bySPC", colors = "location"),
    aff = list(dir = "bySPC", colors = "location"),
    atl = list(dir = "bySPC", colors = "location"),
    chl = list(dir = "bySPC", colors = "location"),
    gem = list(dir = "bySPC", colors = "location"),
    gum = list(dir = "bySPC", colors = "location"),
    gut = list(dir = "bySPC", colors = "location"),
    ind = list(dir = "bySPC", colors = "location"),
    nig = list(dir = "bySPC", colors = "location"),
    pue = list(dir = "bySPC", colors = "location"),
    ran = list(dir = "bySPC", colors = "location"),
    tan = list(dir = "bySPC", colors = "location"),
    uni = list(dir = "bySPC", colors = "location")
)

# Create a results list. Each dataset's processed data and plots are stored
# here and reused when assembling the main and supplementary figures.
results <- list()

# Process each dataset using the directory and colour scheme defined
# in the dataset list.
for(dat in names(dataset)) {
    dat_info <- dataset[[dat]]
    dat_dir <- dat_info$dir
    # print(dat_dir)
    color <- dat_info$colors
    # print(color)

    message("Processing: ", dat)



    
  
# ============================================================
# Define the project and output paths. These can be supplied as
# command-line arguments, allowing the script to run from different
# project directories without changing paths in the code.
# ############################
# CONFIG
# ############################

# ============================================================
# Read command-line arguments. get_arg() is defined in
# helper_functions.R and returns the supplied value or its default.
# ============================================================
# Parse command line arguments from Snakemake
# ============================================================
args <- commandArgs(trailingOnly = TRUE)

# ============================================================
# Input/output locations:
# - base_path:   project root directory
# - figure_path: destination for the generated figures
# - logos_path:  species logos used in plot legends
# - spec_colors: species metadata and colour definitions
# - geo_colors:  geographic metadata and colour definitions
# ============================================================
# Paths passed from Snakemake
# ============================================================
base_path      <- get_arg("--base_path", ".")
figure_path     <- get_arg("--figure_path", file.path(base_path, "figures"))
logos_path      <- get_arg("--logos_path", file.path(base_path, "metadata/logos_hamlet"))
spec_colors     <- get_arg("--spec_colors", file.path(base_path, "metadata/species_colors.tsv"))
geo_colors      <- get_arg("--geo_colors", file.path(base_path, "metadata/locations_colors.tsv"))

# ============================================================
# Print the resolved paths to check that the script is using the
# expected project directories and metadata files.
# ============================================================
# Print summary for debugging
# ============================================================
cat("---- CONFIG ----\n")
cat("base_path:      ", base_path, "\n")
cat("figure_path:    ", figure_path, "\n")
cat("logos_path:     ", logos_path, "\n")
cat("spec_colors:    ", spec_colors, "\n")
cat("geo_colors:     ", geo_colors, "\n")
cat("-----------------\n")


# ============================================================
# LOAD METADATA AND DEFINE DATASETS
# ============================================================
# Load species metadata, including the corresponding logos, and
# read the geographic metadata used to colour and label the plots.
# ############################
# ANALYSIS
# ############################

species_info <- add_species_logos(spec_colors, logos_path)
# head(species_info)
geo_table <- read.delim(geo_colors, sep="\t", header=TRUE, stringsAsFactors = FALSE, check.names = FALSE)
# head(geo_table)

# Define the datasets to process. Each identifier corresponds to
# a location, the combined dataset, or a species-level dataset.
#
# dir:
#   Subdirectory containing the genotype matrix and sample metadata:
#   "byLOC" for location-level datasets, "byALL" for combined
#   datasets, and "bySPC" for species-level datasets.
#
# colors:
#   "species" colours samples by species;
#   "location" colours samples by geographic location.
#
# To add or remove a dataset, update this list and ensure that its
# genotype matrix, sample file and PERMANOVA/PERMDISP results exist.
# Define your locations and PCs of interest
dataset <- list(
    arc = list(dir = "byLOC", colors = "species"),
    bar = list(dir = "byLOC", colors = "species"),
    bel = list(dir = "byLOC", colors = "species"),
    boc = list(dir = "byLOC", colors = "species"),
    flk = list(dir = "byLOC", colors = "species"),
    gun = list(dir = "byLOC", colors = "species"),
    hon = list(dir = "byLOC", colors = "species"),
    liz = list(dir = "byLOC", colors = "species"),
    pri = list(dir = "byLOC", colors = "species"),
    qui = list(dir = "byLOC", colors = "species"),
    all_s = list(dir = "byALL", colors = "species"),
    all_l = list(dir = "byALL", colors = "location"),
    abe = list(dir = "bySPC", colors = "location"),
    aff = list(dir = "bySPC", colors = "location"),
    atl = list(dir = "bySPC", colors = "location"),
    chl = list(dir = "bySPC", colors = "location"),
    gem = list(dir = "bySPC", colors = "location"),
    gum = list(dir = "bySPC", colors = "location"),
    gut = list(dir = "bySPC", colors = "location"),
    ind = list(dir = "bySPC", colors = "location"),
    nig = list(dir = "bySPC", colors = "location"),
    pue = list(dir = "bySPC", colors = "location"),
    ran = list(dir = "bySPC", colors = "location"),
    tan = list(dir = "bySPC", colors = "location"),
    uni = list(dir = "bySPC", colors = "location")
)

# Store the analysis outputs for each dataset. The results are
# retrieved later when assembling the main and supplementary figures.
# Create a list to store plots and analysis results for each dataset
results <- list()

# Process each dataset using the directory and colour scheme defined
# in the dataset list.
for(dat in names(dataset)) {
  dat_info <- dataset[[dat]]
  dat_dir <- dat_info$dir
  # print(dat_dir)
  color <- dat_info$colors
  # print(color)  

  message("Processing: ", dat)


  #-----------------------------------
  # Identify the genotype matrix, sample metadata and pairwise
  # PERMANOVA/PERMDISP results corresponding to the current dataset.
  # The combined datasets use shared genotype/sample files and
  # dedicated result tables; other datasets are matched by identifier.
  #-----------------------------------
  gtmat_file <- file.path(base_path, "2_popgen", dat_dir, if (dat %in% c("all_s", "all_l")) "all.agg.ld_pruned_gtmat.traw" else paste0(dat, "_ld_pruned_gtmat.traw"))
  sample_file <- file.path(base_path, if (dat %in% c("all_s", "all_l")) "metadata/geno_names.txt" else paste0("2_popgen/", dat_dir, "/", dat, ".txt"))
  perm_file <- if (dat == "all_s") file.path(base_path, "2_popgen", dat_dir, "permanova_results/all.lm.pairwise.csv") else if (dat == "all_l") file.path(base_path, "2_popgen", dat_dir, "permanova_results/all.sm.pairwise.csv") else list.files(file.path(base_path, "2_popgen", dat_dir, "permanova_results"), pattern = paste0(dat, ".*\\.csv$"), full.names = TRUE)
  # print(gtmat_file)
  # print(sample_file)
  # print(perm_file)


  #-----------------------------------
  # Run the genotype-based PCA and extract the individual scores
  # (eigenvectors) and the variance explained by each component.
  #-----------------------------------
  pca_res <- pca_analysis(gtmat_file, sample_file, color_by = color)
  pca_eigen <- pca_res$eigen
  pca_var   <- pca_res$var
  # print(pca_res)
  # print(pca_eigen)
  # print(pca_var)

  #-----------------------------------
  # PCA plot
  #-----------------------------------
  if (dat %in% c("all_s", "all_l")) {
      # For the "all" dataset, generate three PCA plots (PC1-2, PC3-4, PC5-6)
      p_pca1 <- pca_plot_all(pca_eigen, "PC1", "PC2", species_info, pca_var) %>% annotate_figure(., top = text_grob("(a)", color = "black", face = "bold", size = 20, x = unit(0, "lines"), vjust=0, hjust=0))
      p_pca2 <- pca_plot_all(pca_eigen, "PC3", "PC4", species_info, pca_var) %>% annotate_figure(., top = text_grob("(b)", color = "black", face = "bold", size = 20, x = unit(0, "lines"), vjust=0, hjust=0))
      p_pca3 <- pca_plot_all(pca_eigen, "PC5", "PC6", species_info, pca_var) %>% annotate_figure(., top = text_grob("(c)", color = "black", face = "bold", size = 20, x = unit(0, "lines"), vjust=0, hjust=0))
  } else {
      # For all other datasets, generate only PC1-2 and PC3-4
      p_pca1 <- pca_plot(pca_eigen, "PC1", "PC2", species_info, geo_table, pca_var, color_by = color)
      p_pca2 <- pca_plot(pca_eigen, "PC3", "PC4", species_info, geo_table, pca_var, color_by = color)
      p_pca3 <- NULL
  }


  #-----------------------------------
  # PCA variance
  #-----------------------------------
  pca_var_df <- data.frame(PC=as.numeric(rownames(pca_var)), Variance = pca_var$X0)
  # print(pca_var_df)
  p_var <- plot_variance(pca_var_df, dat)


  # -----------------------------------
  # PERMANOVA + PERMDISP (filter <5 inds per species inside perm_f)
  #-----------------------------------
  p_perm <- plot_permanova_permdisp(perm_file, species_info, geo_table, color_by = color, params_legend = if(dat %in% c("bel", "uni")) c(0.4, 0.8) else if(dat %in% c("all_s", "all_l")) c(0.3, 0.7) else "none")


  # -----------------------------------
  # FST (filter < 3 inds per species)
  #-----------------------------------
  # p_fst <- fst_analysis(gtmat_file, color_by = color, species_info, geo_table, dat)


  #-----------------------------------
  # Keep all outputs together under the dataset identifier. The final figure
  # sections retrieve the relevant plots from this list.
  #-----------------------------------
  results[[dat]] <- list(
    pca_f = p_pca1,
    pca_s = p_pca2,
    pca_t = p_pca3,
    variance_plot = p_var,
    permanova = p_perm$plot,
    t_permanova = p_perm$data
  )
}


# ############################
# ASSEMBLE AND SAVE FIGURES
# ############################
# The sections below combine the plots stored in 'results'. To change which
# datasets appear in a figure, edit the relevant dataset identifiers here.
# Figure dimensions and resolution are specified in each ggsave() call.

# Select the location-level datasets used in the main figure.
results_locations <- results[names(results) %in% c("hon", "bel", "boc", "pri")]
keep_names <- names(results_locations)
# print(keep_names)

# Create common legends
leg <- legend_plot(species_info, gen = TRUE)
leg_g <- legend_geo(geo_table, gen = TRUE)

# Create common figure aesthetics for species and location color code
location_colors <- setNames(
  geo_table$Color,
  geo_table$geo
)

species_colors <- setNames(
  as.character(species_info$Color),
  as.character(species_info$spec)
)

########## FIGURE 2 ############
# Extract the PCA plots for the selected locations and arrange them
# into a common grid. The FST table is then prepared for the FST plotting function.
# PCA and FST plots are then assembled.
all_pcas <- lapply(results_locations, `[[`, "pca_f")
pca_grid <- plot_grid(plotlist = all_pcas,
                      ncol = 2,
                      align = "v",
                      axis = "tb",
                      scale = 1)

# Read the genome-wide pairwise FST estimates generated by PIXY.
# The file contains population pairs and their weighted FST values.
fst <- read.table(
  file.path(base_path, "2_popgen", "byALL", "all.flt_fst.min3.txt"),
  header = TRUE,
  sep = "\t",
  stringsAsFactors = FALSE
)
# head(fst)

fst_plot <- fst %>%
  select(pop1, pop2, avg_wc_fst)
# head(fst_plot)

# Generate the pairwise FST comparison plot.
pC <- plot_pairwise_metric(
  fst_plot,
  metric = "avg_wc_fst",
  xlab = expression(F[ST]),
  location_colors = location_colors,
  species_colors = species_colors,
  species_meta = species_info
)

# Combine the location-level PCA grid and pairwise FST plot into
# the final main Figure 2 and save it as a high-resolution PNG.
figure2 <- ggarrange(
  pca_grid,
  pC,
  NULL,
  labels = c("(a)", "(b)", ""),
  font.label = list(size = 24, face = "bold"),
  nrow = 3,
  heights = c(7, 6, 0.3)
)

ggsave(
  filename = file.path(figure_path, "Fig2_pairFST.png"),
  plot = figure2,
  width = 20,
  height = 27,
  units = "in",
  dpi = 150,          # moderate dpi to reduce file size but keep quality
  type = "cairo-png"  # better compression and anti-aliasing
)


########## FIGURE S8 ############
# Use the PIXY pairwise FST table to generate the supplementary
# violin plot of the distribution of pairwise FST values across FST categories.
figureS8 <- plot_fst_categories(
  df = fst
)

ggsave(
  filename = file.path(figure_path, "FigS8_gFSTviolin.png"),
  plot = figureS8,
  width = 6.5,
  height = 6.5
)


########## FIGURE S9 ############
# # Combined genetic space with legend
# # Access each PCA plot for the "all" dataset
# pca1 <- results[["all_s"]][["pca_f"]]
# pca2 <- results[["all_s"]][["pca_s"]]
# pca3 <- results[["all_s"]][["pca_t"]]

# plot <- ggarrange(
#   pca1,
#   pca2,
#   pca3,
#   nrow = 3,
#   ncol = 1,
#   common.legend=T,
#   legend = "right"
#   )

# figureS9 <- ggarrange(
#   NULL,
#   plot,
#   nrow = 2,
#   ncol = 1,
#   heights = c(0.02, 15)
#   )

# ggsave(
#   filename = file.path(figure_path, "FigS9_gAllPCA.png"),
#   plot = figureS9,
#   width = 6, 
#   height = 16, 
#   units = "in",
#   dpi = 150, 
#   type = "cairo-png"
# )


########## FIGURE S10 ############
# Variance of Principal Components for combined genetic space
figureS10 <- results[["all_s"]][["variance_plot"]]

ggsave(
  filename = file.path(figure_path, "FigS10_gAllVAR.png"),
  plot = figureS10,
  width = 8.27, 
  height = 5.22, 
  units = "in",
  dpi = 150,
  type = "cairo-png"
)


########## FIGURE S11 ############
# Genome-wide weighted FST and linkage-disequilibrium patterns for
# the combined genotypic dataset.

# Read the window-based FST estimates generated by VCFtools.
# Rename the columns to the standard names expected by the plotting
# helper functions, then calculate cumulative genomic coordinates
# across chromosomes for genome-wide visualisation.
fst_gen <- read.table(
  file.path(base_path, "2_popgen", "byALL", "all.flt.fst.50kb.tsv"),
  header = TRUE,
  sep = "\t",
  stringsAsFactors = FALSE
)
# head(fst_gen)

fst_gen <- fst_gen %>%
  rename(
    chromosome = CHROM,
    window_pos_1 = BIN_START,
    window_pos_2 = BIN_END,
    n_variants = N_VARIANTS,
    weight_fst = WEIGHTED_FST,
    mean_fst = MEAN_FST
  )
# head(fst_gen)

# Add genomic coordinates
fst_genome <- add_genome_position(fst_gen)

fst_window <- fst_genome$data
chromosome_info <- fst_genome$chromosomes

# Plot weighted FST across genomic windows. The 99th percentile
# is used as the threshold for highlighting high-FST windows.
pA <- plot_genome_fst(
  fst_window,
  chromosome_info,
  percentile = 0.99,
  fst_column = "weight_fst"
)

# Generate the LD plot for the combined dataset and arrange it
# below the genome-wide FST panel.
figureS11b <- build_ld_plot("all", location_colors)

figureS11 <- ggarrange(
  pA,
  figureS11b,
  nrow = 2,
  labels = c("(a)", "(b)"),
  font.label = list(size = 24, face = "bold"),
  heights = c(1, 4)
)

ggsave(
  filename = file.path(figure_path, "FigS11_gAllLD.png"),
  plot = figureS11,
  width = 10,
  height = 11,
  units = "in",
  dpi = 150,
  type = "cairo-png"
)


########## FIGURE S12 ############
# PERMANOVA/PERMDISP results for the combined genotypic dataset.
figureS12 <- results[["all_s"]][["permanova"]]

ggsave(
  filename = file.path(figure_path, "FigS12_gAllPERM.png"),
  plot = figureS12,
  width = 7.5,
  height = 7.5,
  units = "in",
  dpi = 150,
  type = "cairo-png"
)


########## FIGURE S13 ############
# Supplementary PCA panels (PC3-PC4) for the selected locations.
# Extract the second PCA panel for each selected location, arrange
# the panels in a grid and add the common species legend.
all_pca_s <- lapply(results_locations, `[[`, "pca_s")
pca_s_grid <- plot_grid(
  plotlist = all_pca_s,
  ncol = 2,
  rel_widths = c(1, 1),
  scale = 0.95,
  labels = c("(a)", "(b)", "(c)", "(d)"),
  label_size = 24
  )

figureS13 <- ggarrange(
  pca_s_grid,
  NULL,
  leg,
  NULL,
  nrow = 4,
  heights = c(12, 0.3, 1, 0.05)
)

ggsave(
  filename = file.path(figure_path, "FigS13_gLocSUP.png"),
  plot = figureS13,
  width = 14,
  height = 17,
  units = "in",
  dpi = 300,
  type = "cairo-png"
)


########## FIGURE S14 ############
# Linkage-disequilibrium across the selected locations.
ld_datasets <- c("bel", "boc", "hon", "pri")

ld_plots <- lapply(
  ld_datasets,
  build_ld_plot,
  location_colors = location_colors
)

ld_grid <- plot_grid(
  plotlist = ld_plots,
  ncol = 2,
  align = "v",
  axis = "tb",
  labels = c("(a)", "(b)", "(c)", "(d)"),
  label_size = 24,
  scale = 1
)

# PCA on left, LD on right
# figure2_top <- plot_grid(
#   pca_grid,
#   ld_grid,
#   ncol = 2,
#   rel_widths = c(1, 1)
# )

figures14 <- ld_grid

ggsave(
  filename = file.path(figure_path, "FigS14_locLD.png"),
  plot = figures14,
  width = 16,
  height = 14,
  units = "in",
  dpi = 150,
  type = "cairo-png"
)


########## FIGURE S15 ############
# PERMANOVA/PERMDISP results for the selected locations.
all_perm <- lapply(results_locations, `[[`, "permanova")
figureS15 <- plot_grid(plotlist = all_perm, ncol = 2, rel_widths = c(1, 1), scale = 0.95)

ggsave(filename = file.path(figure_path, "FigS15_gLocPERM.png"),
       plot = figureS15,
       width = 10,
       height = 10,
       units = "in",
       dpi = 150,
       type = "cairo-png"
)


########## FIGURE S16 ############
# Per species genotypic space: PCA panels + LD + PERMANOVA/PERMDISP results
# ld_spe_datasets <- c(pue = "pue", nig = "nig", uni = "uni")
# ld_spe_plots <- lapply(
#   ld_spe_datasets,
#   build_ld_plot,
#   setNames(
#     species_info$Color,
#     species_info$spec
#   )
# )

# pca_pue_f <- results[["pue"]][["pca_f"]]
# pca_pue_s <- results[["pue"]][["pca_s"]] %>% annotate_figure(., top=NULL)
# ld_pue <- ld_spe_plots[["pue"]]
# perm_pue <- results[["pue"]][["permanova"]]
# pue <- plot_grid(pca_pue_f, pca_pue_s, ld_pue, perm_pue, ncol = 4, rel_widths = c(1, 1, 1, 1), scale=0.95)

# pca_nig_f <- results[["nig"]][["pca_f"]]
# pca_nig_s <- results[["nig"]][["pca_s"]]
# ld_nig <- ld_spe_plots[["nig"]]
# perm_nig <- results[["nig"]][["permanova"]]
# nig <- plot_grid(pca_nig_f, pca_nig_s, ld_nig, perm_nig, ncol = 4, rel_widths = c(1, 1, 1, 1), scale=0.95)

# pca_uni_f <- results[["uni"]][["pca_f"]]
# pca_uni_s <- results[["uni"]][["pca_s"]]
# ld_uni <- ld_spe_plots[["uni"]]
# perm_uni <- results[["uni"]][["permanova"]]
# uni <- plot_grid(pca_uni_f, pca_uni_s, ld_uni, perm_uni, ncol = 4, rel_widths = c(1, 1, 1, 1), scale=0.95)

# figureS16 <- plot_grid(
#   pue,
#   NULL,
#   nig,
#   NULL,
#   uni,
#   NULL,
#   leg_g,
#   NULL,
#   ncol = 1,
#   nrow = 8,
#   rel_heights = c(6, 0.2, 6, 0.2, 6, 0.2, 2, 0.05),
#   rel_widths = c(20, 20, 20, 20, 20, 20, 16, 20)
#   )

# ggsave(
#   filename = file.path(figure_path, "FigS16_gSpe.png"),
#   plot = figureS16,
#   width = 18,
#   height = 18,
#   units = "in",
#   dpi = 150,
#   type = "cairo-png"
# )


########## TABLE S6 ############
# LD results in supplementary table 6
# create_ld_summary_table(
#   datasets = c("bel", "boc", "hon", "pri", "all", "pue", "nig", "uni")
# )

########## TABLE S7 ############
# PERMANOVA/PERMDISP results in supplementary table 7
# create_permanova_table(
#     base_path = base_path,
#     species_info = species_info,
#     geo_table = geo_table,
#     output_file = file.path(
#       figure_path,
#       "TableS7.csv"
#     ) 
# )
