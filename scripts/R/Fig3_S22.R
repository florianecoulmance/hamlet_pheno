# by: Floriane Coulmance: 16/08/2024
#
# PURPOSE
# Analyse phenotypic divergence, genetic differentiation and
# prezygotic reproductive isolation (RI) between species.
# The script reads phenotypic PCA results, pairwise FST estimates
# and assortative mating data, then combines these measures to
# examine their relationships at the Greater Caribbean 
# (all species and locations) scale and within locations.
# It generates three-dimensional representations of the
# speciation hypercube and correlation figures.
#
# USAGE
# Run through the project workflow or directly with:
#   Rscript Fig3_S22.R
#
# The helper_functions.R file and all input files must be available
# in the directory structure defined in the CONFIG section below.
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
library(ggimage)
library(scales)
library(dplyr)
library(stringr)
library(ggtext)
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
library(vegan)
library(knitr)
library(plotly)
library(base64enc)
library(scatterplot3d)
library(nlme)
library(lme4)
library(lmerTest)
library(openxlsx)
library(gridGraphics)
library(magick)
library(gtable)


# ############################
# CONFIG
# ############################
# Define the project directories and input files used throughout the
# analysis. Update base_path if the project is moved to another location.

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
# - base_path:          project root directory
# - figure_path:        destination for the generated figures
# - path_phenotypes:    directory containing phenotypic PCA results
# - path_genotypes_all: directory containing combined genotype results
# - path_genotypes_loc: directory containing location-level genotype results
# - fst_all_file:       global pairwise FST results
# - fst_loc_file:       location-level pairwise FST results
# - association_file:   assortative mating data
# - transect_file:      species abundance/count data
# - logos_path:         species logos used in plots
# - spec_colors:        species metadata and colour definitions
# - geo_colors:         geographic metadata and colour definitions
# ============================================================
# Paths passed manually
# ============================================================
base_path      <- "/Users/fcoulman/Desktop/hamlet_pheno/3_CHAPTER3/hamlet_pheno/"
figure_path     <- file.path(base_path, "figures")
path_phenotypes <- file.path(base_path, "1_phenotyping/pca")
path_genotypes_all <- file.path(base_path, "2_popgen/byALL")
path_genotypes_loc <- file.path(base_path, "2_popgen/byLOC")
fst_all_file <- file.path(figure_path, "TableS5.tex")
fst_loc_file <- file.path(figure_path, "TableS4.tex")
association_file <- file.path(base_path, "metadata/assortative_mating.csv")
transect_file <- file.path(base_path, "metadata/assortative_counts.csv")
logos_path      <- file.path(base_path, "metadata/logos_hamlet")
spec_colors     <- file.path(base_path, "metadata/species_colors.tsv")
geo_colors      <- file.path(base_path, "metadata/locations_colors.tsv")

# Create the figure directory if it does not already exist.
if (!dir.exists(figure_path)) {
  dir.create(
    figure_path,
    recursive = TRUE
  )
}

# ============================================================
# Print the resolved paths. This is useful for checking that Snakemake (or
# a manual run) is pointing to the expected input and output directories.
# ============================================================
# Print summary for debugging
# ============================================================
cat("---- CONFIG ----\n")
cat("base_path:      ", base_path, "\n")
cat("figure_path:    ", figure_path, "\n")
cat("path_phenotypes:", path_phenotypes, "\n")
cat("path_genotypes_all:", path_genotypes_all, "\n")
cat("path_genotypes_loc:", path_genotypes_loc, "\n")
cat("association_file:", association_file, "\n")
cat("logos_path:     ", logos_path, "\n")
cat("spec_colors:    ", spec_colors, "\n")
cat("geo_colors:     ", geo_colors, "\n")
cat("-----------------\n")


# ############################
# LOAD METADATA
# ############################
# Load species and geographic metadata for use in the analyses and plots.
species_info <- add_species_logos(spec_colors, logos_path)
# head(species_info)
geo_table <- read.delim(geo_colors, sep="\t", header=TRUE, stringsAsFactors = FALSE, check.names = FALSE)
# head(geo_table)

# ############################
# PHENOTYPIC DIVERGENCE
# ############################
# Identify the available phenotypic PCA files and select the datasets
# used in the analysis. Calculate pairwise phenotypic distances using
# both the Euclidean distance and LDA-based approaches.
message("\n========================================")
message("PHENOTYPIC DIVERGENCE")
message("========================================")

# Identify all phenotype PCA files in the input directory.
pheno_files <- list.files(
  path = path_phenotypes,
  pattern = "_PCs\\.csv$",
  recursive = TRUE,
  full.names = TRUE
)

# Stop the analysis if no phenotype PCA files are available.
if (length(pheno_files) == 0) {
  stop(
    "No phenotype PCA files found in: ",
    path_phenotypes
  )
}

message(
  "Phenotype files found: ",
  length(pheno_files)
)
# print(pheno_files)

# Extract the dataset identifiers, geographic location codes and
# analysis levels from the phenotype PCA filenames.
pheno_info <- tibble(
    file = pheno_files,
  
    dataset = basename(file) %>%
    str_remove("_PCs\\.csv$")
  ) %>%
  mutate(
    location_code = str_extract(
      dataset,
      "(?<=lab_)[A-Za-z]+(?=[0-9_])"
    ),
    level = case_when(
      
      str_detect(
        dataset,
        "^lab_571_"
      ) ~ "all",
      
      TRUE ~ "location"
    )
  ) %>%
  filter(
    dataset %in% c(
      "lab_flo29_left_noflash",
      "lab_boc229_left_noflash",
      "lab_bel46_left_noflash",
      "lab_571_left_noflash"
    )
  )
# print(pheno_info$level)

# Initialise lists to store the pairwise phenotypic distances
# calculated for each dataset using the two approaches.
pheno_distances <- vector(
  "list",
  nrow(pheno_info)
)

pheno_distances_lda <- vector(
  "list",
  nrow(pheno_info)
)

# Calculate pairwise phenotypic distances for each selected dataset.
# Both the Euclidean distance and LDA-based methods use the corresponding PCA
# file, dataset identifier, analysis level and metadata.
for (i in seq_len(nrow(pheno_info))) {
  
  message(
    "\nPhenotype dataset ",
    i,
    "/",
    nrow(pheno_info),
    ": ",
    pheno_info$dataset[i]
  )
  
  pheno_distances[[i]] <-
    calculate_pheno_distance(
      pca_file = pheno_info$file[i],
      dataset = pheno_info$dataset[i],
      level = pheno_info$level[i],
      species_info = species_info,
      geo_table = geo_table
    )
  
  pheno_distances_lda[[i]] <-
    calculate_pheno_distance_lda(
      pca_file = pheno_info$file[i],
      dataset = pheno_info$dataset[i],
      level = pheno_info$level[i],
      species_info = species_info,
      geo_table = geo_table
    )
}

# The Euclidean distance results are retained as a list.
# pheno_distances <- bind_rows(
#   pheno_distances
# )

# Combine the LDA-based pairwise distances from each dataset
# into a single data frame.
pheno_distances_lda <- bind_rows(
  pheno_distances_lda
)


# ############################
# GENETIC DIFFERENTIATION (FST)
# ############################
# Read and combine the location-level and global pairwise FST results.
# The helper function standardises the input tables and prepares the
# genetic differentiation data for subsequent comparisons.
message("\n========================================")
message("GENETIC DIFFERENTIATION (FST)")
message("========================================")

geno_distances_fst <- read_fst_tables(
  s4_file = fst_loc_file,
  s5_file = fst_all_file,
  species_info = species_info,
  geo_table = geo_table
)


# ############################
# PREZYGOTIC REPRODUCTIVE ISOLATION
# ############################
# Calculate prezygotic reproductive isolation (RI) from assortative mating data.
# Observed spawning pairings are compared with expected pairings based
# on species abundances, both globally and within individual locations.
message("\n========================================")
message("PREZYGOTIC REPRODUCTIVE ISOLATION")
message("========================================")

# Read species abundance/count data and convert the relevant columns
# to the appropriate data types.
transect <- read.csv(
  transect_file,
  stringsAsFactors = FALSE
) %>%
  mutate(
    Location = as.character(Location),
    species = as.character(species),
    count = as.numeric(count)
  )

# Read assortative mating data and standardise the column types.
association <- read.csv(
  association_file,
  stringsAsFactors = FALSE
) %>%
  mutate(
    Location = as.character(Location),
    species1 = as.character(species1),
    species2 = as.character(species2),
    spawning = as.numeric(spawning)
  )

# Identify the locations represented in the association dataset.
locations <- sort(
  unique(
    association$Location
  )
)


# ------------------------------------------------------------
# Greater Caribbean scale (all locations)
# prezygotic reproductive isolation
# ------------------------------------------------------------
# Aggregate observed spawning pairings across all locations and
# calculate the relative abundance of each species in the full dataset.
association_global <- association %>%
  group_by(
    species1,
    species2
  ) %>%
  summarise(
    count = sum(
      spawning,
      na.rm = TRUE
    ),
    .groups = "drop"
  )

# Calculate the total abundance and relative proportion of each species.
global_species_counts <- transect %>%
  group_by(species) %>%
  summarise(
    count = sum(count),
    .groups = "drop"
  ) %>%
  mutate(
    proportion = count / sum(count)
  )

# Estimate Greater Caribbean prezygotic reproductive isolation by comparing observed and
# expected spawning pairings based on species abundances.
RI_global <- calculate_global_RI(
  association_global,
  global_species_counts,
  species1_col = "species1",
  species2_col = "species2",
  spawning_count_col = "count",
  species_col = "species",
  species_count_col = "count")

# Standardise Greater Caribbean prezygotic RI results:
# Extract the observed and expected pairings and the prezygotic RI estimate.
# Add the species and Greater Caribbean dataset identifiers to facilitate
# merging with the phenotype and genotype datasets.
asso_RI_global <- RI_global$results %>%
  select(
    species1,
    species2,
    observed,
    expected,
    RI
  ) %>%
  rename(
    distance_asso = RI
  ) %>%
  mutate(
    level = "all",
    Location = "all"
  )

# Retain the global species proportions for subsequent use.
asso_prop_global <- RI_global$species_proportions %>%
  mutate(
    level = "all",
    Location = "all"
  )


# ------------------------------------------------------------
# Within location
# prezygotic reproductive isolation
# ------------------------------------------------------------
# Initialise lists to store RI estimates and species proportions
# calculated independently for each location.
asso_RI_location <- vector(
  "list",
  length(locations)
)

asso_prop_location <- vector(
  "list",
  length(locations)
)

# Calculate reproductive isolation separately for each location.
for (i in seq_along(locations)) { 
  loc <- locations[i]
  
  message(
    "\nAssociation location ",
    i,
    "/",
    length(locations),
    ": ",
    loc
  )
  
  # Extract location-specific data
  # Select the observed spawning pairings and species abundances
  # corresponding to the current location.
  pairing_table <- association %>%
    filter(
      Location == loc
    ) %>%
    select(
      species1,
      species2,
      spawning
    ) %>%
    rename(
      count = spawning
    )
  # print(pairing_table)
  
  species_counts <- transect %>%
    filter(
      Location == loc
    ) %>%
    mutate(
      proportion = count / sum(count)
    )
  # print(species_counts)
  
  # Calculate location-specific RI
  # Compare the observed spawning pairings with the expected pairings
  # based on the relative abundance of species at this location.
  RI <- calculate_global_RI(
    pairing_table,
    species_counts,
    species1_col = "species1",
    species2_col = "species2",
    spawning_count_col = "count",
    species_col = "species",
    species_count_col = "count")
  # print(RI$results)
  
  # Standardise location-level RI results
  # Extract the RI estimates and species proportions, then add the
  # corresponding location identifier and analysis level.
  asso_RI_location[[i]] <-
    RI$results %>%
    select(
      species1,
      species2,
      observed,
      expected,
      RI
    ) %>%
    rename(
      distance_asso = RI
    ) %>%
    mutate(
      level = "location",
      Location = loc
    )
  
  asso_prop_location[[i]] <- 
    RI$species_proportions %>%
    mutate(
      level = "location",
      Location = loc
    )
}


# ------------------------------------------------------------
# Combine global and location-level prezygotic RI estimates
# ------------------------------------------------------------
# Merge all RI results into a single data frame and standardise
# the geographic name used for Bocas del Toro.
asso_RI <- bind_rows(
  asso_RI_global,
  bind_rows(
    asso_RI_location
  ) 
) %>% mutate(
  Location = dplyr::recode(
    Location,
    "Bocas del Toro" = "Panama"
  )
)

# Filter this pair a-posteriori because of not enough data points (observations)
asso_RI %>% filter(species1 == "aberrans", species2 == "puella")


# ------------------------------------------------------------
# Separate within-species and between-species prezygotic RI
# ------------------------------------------------------------
# Extract prezygotic RI estimates for pairings involving individuals of the
# same species (within-species) and different species (between-species).

# Within-species prezygotic RI
RI_within <- asso_RI %>%
  group_by(level, Location) %>%
  filter(species1 == species2) %>%
  select(species = species1, RI_within = distance_asso)

# Between-species prezygotic RI
RI_between <- asso_RI %>%
  group_by(level, Location) %>%
  filter(species1 != species2) %>%
  select(species1, species2, RI_between = distance_asso)


# ------------------------------------------------------------
# Calculate mean prezygotic RI for inter-species pairs
# ------------------------------------------------------------
# Combine the within-species prezygotic RI of each species with the corresponding
# between-species prezygotic RI. Calculate the mean of these three components
# to obtain an overall prezygotic RI estimate for each inter-species pair.
RI_inter_species <- RI_between %>%
  left_join(
    RI_within %>% rename(species1 = species, RI_species1 = RI_within),
    by = c("species1", "level", "Location")
  ) %>%
  left_join(
    RI_within %>% rename(species2 = species, RI_species2 = RI_within),
    by = c("species2", "level", "Location")
  ) %>%
  mutate(
    RI_mean = (RI_species1 + RI_species2 + RI_between) / 3
  )

# Exclude the global and Jamaica - Guna Yala results, rename the prezygotic
# RI components and retain the variables required for subsequent analyses.
RI_inter_species <- RI_inter_species %>%
  filter(!(Location %in% c("all", "Jamaica - Guna Yala"))) %>%
  rename(RI = RI_mean,
         component_species1 = RI_species1,
         component_species2 = RI_species2,
         component_inter = RI_between) %>%
  ungroup() %>%
  select(Location, species1, species2, RI, component_species1, component_species2, component_inter)

# Export the inter-species RI estimates as supplementary Table S8.
# write.xlsx(RI_inter_species, file.path(figure_path, "TableS8.xlsx"))
# writeLines(
#   knitr::kable(
#     RI_inter_species,
#     format = "latex",
#     booktabs = TRUE,
#     row.names = FALSE,
#     escape = TRUE
#   ),
#   con = file.path(
#     figure_path,
#     "TableS8.tex"
#   )
# )

# Prepare the observed and expected spawning pairings for supplementary
# Table S9, excluding the global and Jamaica - Guna Yala results.
asso_RI <- asso_RI %>% filter(!(Location %in% c("all", "Jamaica - Guna Yala"))) %>%
  rename(observed_pairing = observed,
         expected_pairing = expected) %>%
  ungroup() %>%
  select(Location, species1, species2, expected_pairing, observed_pairing)

# Export the observed and expected spawning pairings as supplementary Table S9.
# write.xlsx(asso_RI, file.path(figure_path, "TableS9.xlsx"))
# writeLines(
#   knitr::kable(
#     asso_RI,
#     format = "latex",
#     booktabs = TRUE,
#     row.names = FALSE,
#     escape = TRUE
#   ),
#   con = file.path(
#     figure_path,
#     "TableS9.tex"
#   )
# )


# ------------------------------------------------------------
# Prepare RI data for integration with phenotype and genotype results
# ------------------------------------------------------------
# Add the analysis level to the inter-species RI estimates and retain
# the variables required to match species pairs across datasets.
RI_inter_species <- RI_inter_species %>%
  mutate(level = "location") %>%
  select(level, Location, species1, species2, RI, component_species1, component_species2, component_inter)

# Define the inter-species pairs retained for the global RI estimates.
species_pairs <- tibble::tribble(
  ~species1,    ~species2,
  "aberrans",   "indigo",
  "indigo",     "puella",
  "indigo",     "unicolor",
  "nigricans",  "unicolor",
  "aberrans",   "unicolor",
  "indigo",     "nigricans",
  "nigricans",  "puella",
  "puella",     "unicolor",
  "aberrans",   "nigricans",
  "aberrans",   "puella"
)

# Calculate global mean prezygotic RI for each selected species pair by averaging
# the corresponding location-level estimates.
RI_all <- RI_inter_species %>%
  filter(level == "location") %>%
  filter(is.finite(RI)) %>%
  inner_join(species_pairs, by = c("species1", "species2")) %>%
  group_by(species1, species2) %>%
  summarise(
    RI = mean(RI),
    .groups = "drop"
  ) %>%
  mutate(
    level = "all",
    Location = "all"
  ) %>%
  select(level, Location, species1, species2, RI)

# Combine location-level and global inter-species RI estimates.
RI <- bind_rows(
  RI_inter_species,
  bind_rows(
    RI_all
  ) 
)


# ############################
# INTERSECTIONS
# ############################
# Combine the phenotypic distances, genetic differentiation estimates
# and reproductive isolation estimates using the shared species-pair,
# location and analysis-level identifiers.
# The resulting datasets provide the basis for examining the relationships
# between phenotypic divergence, genetic differentiation and RI.
message("\n========================================")
message("INTERSECTIONS")
message("========================================")

# Combine the three measures into a single dataset for the
# speciation hypercube analysis.
speciation_hypercube_data <- pheno_distances_lda %>%
  dplyr::inner_join(
    geno_distances_fst,
    by = c(
      "level",
      "Location",
      "species1",
      "species2"
    )
  ) %>%
  dplyr::inner_join(
    RI,
    by = c(
      "level",
      "Location",
      "species1",
      "species2"
    )
  ) %>%
  mutate(distance_asso = RI)
print(speciation_hypercube_data)


# ------------------------------------------------------------
# Prepare pairwise datasets for individual comparisons
# ------------------------------------------------------------
# Combine phenotypic and genetic distances, then separate the 
# Greater Caribbean and within location species comparisons.
pheno_geno_data_all <- pheno_distances_lda %>%
  dplyr::inner_join(
    geno_distances_fst,
    by = c(
      "level",
      "Location",
      "species1",
      "species2"
    )
  ) %>%
  filter(level == "all")

pheno_geno_data_location <- pheno_distances_lda %>%
  dplyr::inner_join(
    geno_distances_fst,
    by = c(
      "level",
      "Location",
      "species1",
      "species2"
    )
  ) %>%
  filter(level == "location")

# Combine phenotypic distances with reproductive isolation estimates
# for the Greater Caribbean and within location species comparisons.
pheno_asso_data_all <- pheno_distances_lda %>%
  dplyr::inner_join(
    RI,
    by = c(
      "level",
      "Location",
      "species1",
      "species2"
    )
  ) %>%
  filter(level == "all") %>%
  mutate(distance_asso = RI)

pheno_asso_data_location <- pheno_distances_lda %>%
  dplyr::inner_join(
    RI,
    by = c(
      "level",
      "Location",
      "species1",
      "species2"
    )
  ) %>%
  filter(level == "location") %>%
  mutate(distance_asso = RI)

# Combine genetic differentiation with reproductive isolation estimates
# for the Greater Caribbean and within location species comparisons.
geno_asso_data_all <- geno_distances_fst %>%
  dplyr::inner_join(
    RI,
    by = c(
      "level",
      "Location",
      "species1",
      "species2"
    )
  ) %>%
  filter(level == "all") %>%
  mutate(distance_asso = RI)

geno_asso_data_location <- geno_distances_fst %>%
  dplyr::inner_join(
    RI,
    by = c(
      "level",
      "Location",
      "species1",
      "species2"
    )
  ) %>%
  filter(level == "location",
         RI != "-Inf") %>%
  mutate(distance_asso = RI)


# ############################
# HYPERCUBE
# ############################
# Visualise the relationships between phenotypic divergence, genetic
# differentiation and reproductive isolation in three-dimensional space.
# Separate the Greater Caribbean and within location species comparisons
# and generate corresponding three-dimensional scatterplots.
message("\n========================================")
message("HYPERCUBE")
message("========================================")
# Generate the interactive three-dimensional speciation hypercube using the
# combined phenotype, genotype and RI estimates.
# hypercube <- plot_speciation_hypercube(
#   speciation_hypercube_data %>% filter(level == "location")
# )
# print(hypercube)


# Extract Greater Caribbean and within location species pairs
# for the 2D and 3D figure panels.
data_location <- speciation_hypercube_data %>%
  filter(level == "location") #%>%
  #mutate(distance_geno = (distance_geno / (1 - distance_geno)))

data_all <- speciation_hypercube_data %>%
  filter(level == "all") #%>%
  #mutate(distance_geno = distance_geno / (1 - distance_geno))


# ------------------------------------------------------------
# Within location 3D scatterplot
# ------------------------------------------------------------
# Plot phenotypic divergence, genetic differentiation and RI.
# The vertical lines connect each observation to the reference plane.
# The plot is captured as a grid object to allow further formatting.
scatter_location <- scatterplot3d(
  data_location[, c(5, 6, 7)],
  pch = 16,
  color = "#D06495",
  angle = 40,
  cex.symbols = 2,
  type = "h",
  aspect = c(1, 1, 1),
  xlim = c(0, 1),
  ylim = c(0, 1),
  zlim = c(0, 1),
  xlab = "Phenotypic divergence",
  ylab = "",
  zlab = "Prezygotic Reproductive Isolation (RI)",
  lab = c(3, 3, 3),
  x.ticklabs = c(0, 0.5, 1),
  y.ticklabs = c(0, 0.5, 1),
  z.ticklabs = c(0, 0.5, 1),
  font.lab = 2,
  cex.lab = 1.8,
  cex.axis = 1.2
)
# title(main = "Between sympatric species", font.main = 2, cex.main = 1.3)

# Convert the base R plot into a grid object for graphical editing.
grid.echo()

# Remove selected default grid lines and adjust the remaining
# reference lines to improve the appearance of the three-dimensional plot.
grid.gedit("graphics-plot-1-lines-4",
           gp = gpar(lwd = 0))
grid.gedit("graphics-plot-1-lines-6",
           gp = gpar(lwd = 0))
grid.gedit("graphics-plot-1-lines-10",
           gp = gpar(lwd = 0.2, lty = 2))
grid.gedit("graphics-plot-1-lines-11",
           gp = gpar(lwd = 0.2, lty = 2))
grid.gedit("graphics-plot-1-lines-12",
           gp = gpar(lwd = 0.2, lty = 2))
grid.gedit("graphics-plot-1-lines-8",
           gp = gpar(lwd = 0.2, lty = 2))

# Emphasise the main axes
grid.gedit("graphics-plot-1-lines-2",
           gp = gpar(lwd = 3))
grid.gedit("graphics-plot-1-lines-3",
           gp = gpar(lwd = 3))
g <- grid.get("graphics-plot-1-lines-1")
g$gp$lwd[1] <- 3
grid.set("graphics-plot-1-lines-1", g)

# Adjust the appearance of the plotted points.
g_p <- grid.get("graphics-plot-1-points-1")
g_p$gp$fontsize <- 18
g_p$gp$alpha[1] <- 1
grid.set("graphics-plot-1-points-1", g_p)

# Add a label identifying the genetic differentiation axis.
grid.text(
  "Genetic differentiation",
  x = unit(0.78, "npc"),
  y = unit(0.23, "npc"),
  rot = 35,
  gp = gpar(fontface = "bold",
            fontsize = 22)
)

# Capture the edited plot and export it as a high-resolution PNG.
scatter_location <- grid.grab(
  wrap = TRUE
)
png(
  file.path(figure_path, "scatter_location.png"),
  width = 3200,
  height = 3000,
  res = 300
)
grid.draw(scatter_location)
dev.off()
dev.off()

# ------------------------------------------------------------
# Within location 2D plot
# ------------------------------------------------------------
# Generate the two-dimensional plot showing the relationship between
# phenotypic divergence and genetic differentiation, with RI represented
# by colour. Species pairs and locations are labelled in the plot.
p_pheno_geno_location <- plot_speciation_paper(
  data = speciation_hypercube_data,
  species_meta = species_info,
  x = "distance_pheno",
  y = "distance_geno",
  colour = "distance_asso",
  x_label = "Phenotypic divergence",
  y_label = expression(Genetic~differentiation~(F[ST])),
  colour_label = expression(RI),
  label_species_pair = TRUE,
  label_location = TRUE,
  legend_bottom_right = FALSE,
  panel = "location"
)
# p_pheno_geno_location

# Alternative plots showing the relationships between phenotypic
# divergence, genetic differentiation and RI separately.
# p_pheno_asso_location <- plot_speciation_paper(
#   speciation_hypercube_data,
#   species_meta = species_info,
#   x = "distance_pheno",
#   y = "distance_asso",
#   colour = NULL,
#   x_label = "Phenotypic divergence",
#   y_label = expression(RI),
#   colour_label = NULL,
#   label_species_pair = FALSE,
#   label_location = FALSE,
#   legend_bottom_right = FALSE,
#   panel = "location"
# )
# p_pheno_asso_location
# 
# p_geno_asso_location <- plot_speciation_paper(
#   speciation_hypercube_data,
#   species_meta = species_info,
#   x = "distance_geno",
#   y = "distance_asso",
#   colour = NULL,
#   x_label = expression(Genetic~divergence~(F[ST])),
#   y_label = expression(RI),
#   colour_label = NULL,
#   label_species_pair = FALSE,
#   label_location = FALSE,
#   legend_bottom_right = TRUE,
#   panel = "location"
# )
# p_geno_asso_location


# ------------------------------------------------------------
# Greater Caribbean 3D scatterplot
# ------------------------------------------------------------
# Generate the equivalent 3D scatterplot using the
# Greater Caribbean species-pairs.
scatter_all <- scatterplot3d(
  data_all[, c(5, 6, 7)],
  pch = 15,
  color = "#D09F64",
  angle = 40,
  cex.symbols = 2,
  type = "h",
  aspect = c(1, 1, 1),
  xlim = c(0, 1),
  ylim = c(0, 1),
  zlim = c(0, 1),
  xlab = "Phenotypic divergence",
  ylab = "",
  zlab = "Prezygotic Reproductive Isolation (RI)",
  lab = c(3, 3, 3),
  x.ticklabs = c(0, 0.5, 1),
  y.ticklabs = c(0, 0.5, 1),
  z.ticklabs = c(0, 0.5, 1),
  font.lab = 2,
  cex.lab = 1.8,
  cex.axis = 1.2
)
# title(main = "Between species", font.main = 2, cex.main = 1.3)

# Convert the base R plot into a grid object for graphical editing.
grid.echo()

# Remove selected default grid lines and adjust the remaining
# reference lines to improve the appearance of the three-dimensional plot.
grid.gedit("graphics-plot-1-lines-4",
           gp = gpar(lwd = 0))
grid.gedit("graphics-plot-1-lines-6",
           gp = gpar(lwd = 0))
grid.gedit("graphics-plot-1-lines-10",
           gp = gpar(lwd = 0.2, lty = 2))
grid.gedit("graphics-plot-1-lines-11",
           gp = gpar(lwd = 0.2, lty = 2))
grid.gedit("graphics-plot-1-lines-12",
           gp = gpar(lwd = 0.2, lty = 2))
grid.gedit("graphics-plot-1-lines-8",
           gp = gpar(lwd = 0.2, lty = 2))

# Emphasise the main axes
grid.gedit("graphics-plot-1-lines-2", gp = gpar(lwd = 3))
grid.gedit("graphics-plot-1-lines-3", gp = gpar(lwd = 3))
g <- grid.get("graphics-plot-1-lines-1")
g$gp$lwd[1] <- 3
grid.set("graphics-plot-1-lines-1", g)

# Adjust the appearance of the plotted points.
g_p <- grid.get("graphics-plot-1-points-1")
g_p$gp$fontsize <- 18
g_p$gp$alpha[1] <- 1
grid.set("graphics-plot-1-points-1", g_p)

# Add a label identifying the genetic differentiation axis.
grid.text(
  "Genetic differentiation",
  x = unit(0.78, "npc"),
  y = unit(0.23, "npc"),
  rot = 35,
  gp = gpar(fontface = "bold",
            fontsize = 22)
)

# Capture the edited plot and export it as a high-resolution PNG.
scatter_all <- grid.grab(
  wrap = TRUE
)
png(
  file.path(figure_path, "scatter_all.png"),
  width = 3200,
  height = 3000,
  res = 300
)
grid.draw(scatter_all)
dev.off()
dev.off()


# ------------------------------------------------------------
# Greater Caribbean 2D plot
# ------------------------------------------------------------
# Generate the global version of the phenotype-genotype relationship plot.
# Species pairs are labelled, while individual locations are not displayed.
p_pheno_geno_all <- plot_speciation_paper(
  speciation_hypercube_data,
  species_meta = species_info,
  x = "distance_pheno",
  y = "distance_geno",
  colour = "distance_asso",
  x_label = "Phenotypic divergence",
  y_label = expression(Genetic~differentiation~(F[ST])),
  colour_label = expression(RI),
  label_species_pair = TRUE,
  label_location = FALSE,
  legend_bottom_right = FALSE,
  panel = "all"
)
# p_pheno_geno_all

# Alternative plots showing the relationships between phenotypic
# divergence, genetic differentiation and RI separately.
# p_pheno_asso_all <- plot_speciation_paper(
#   speciation_hypercube_data,
#   species_meta = species_info,
#   x = "distance_pheno",
#   y = "distance_asso",
#   colour = NULL,
#   x_label = "Phenotypic divergence",
#   y_label = expression(RI),
#   colour_label = NULL,
#   label_species_pair = FALSE,
#   label_location = FALSE,
#   legend_bottom_right = FALSE,
#   panel = "all"
# )
# p_pheno_asso_all
# 
# p_geno_asso_all <- plot_speciation_paper(
#   speciation_hypercube_data,
#   species_meta = species_info,
#   x = "distance_geno",
#   y = "distance_asso",
#   colour = NULL,
#   x_label = expression(Genetic~divergence~(F[ST])),
#   y_label = expression(RI),
#   colour_label = NULL,
#   label_species_pair = FALSE,
#   label_location = FALSE,
#   legend_bottom_right = TRUE,
#   panel = "all"
# )
# p_geno_asso_all


# ############################
# FINAL PLOTS
# ############################
# Assemble the main and supplementary figures using the plots generated
# above. Figure dimensions and resolution are specified in each ggsave() call.

########## FIGURE 3 ############ 
# Combine the within locations and Greater Caribeean phenotype-genotype-RI plots
# into the main figure, with separate panels for each.
figure3 <- ggarrange(
  p_pheno_geno_location,
  NULL,
  p_pheno_geno_all,
  nrow = 3,
  heights = c(10, 0.2, 10),
  labels = c("(a)", "", "(b)"),
  font.label = list(size = 24, face = "bold")
)

ggsave(
  filename = file.path(figure_path, "Fig3_cube_raw.png"),
  plot = figure3,
  width = 16,
  height = 23,
  units = "in",
  dpi = 300,
  type = "cairo-png"
)


########## FIGURE S22 ############
# Generate supplementary correlation plots showing the pairwise
# relationships between phenotypic divergence, genetic differentiation
# and reproductive isolation.
# The three comparisons are presented separately for the global dataset
# and the location-level datasets.

# ------------------------------------------------------------
# Greater Caribbean pairwise relationships
# ------------------------------------------------------------
# Phenotypic divergence versus genetic differentiation.
p_pheno_geno_all_2 <- plot_speciation_paper(
  pheno_geno_data_all,
  species_meta = species_info,
  x = "distance_pheno",
  y = "distance_geno",
  colour = NULL,
  x_label = "Phenotypic divergence",
  y_label = expression(Genetic~differentiation~(F[ST])),
  colour_label = NULL,
  label_species_pair = FALSE,
  label_location = FALSE,
  legend_bottom_right = FALSE,
  panel = "all"
)
# p_pheno_geno_all_2

# Phenotypic divergence versus reproductive isolation.
p_pheno_asso_all_2 <- plot_speciation_paper(
  pheno_asso_data_all,
  species_meta = species_info,
  x = "distance_pheno",
  y = "distance_asso",
  colour = NULL,
  x_label = "Phenotypic divergence",
  y_label = "Prezygotic RI",
  colour_label = NULL,
  label_species_pair = FALSE,
  label_location = FALSE,
  legend_bottom_right = FALSE,
  panel = "all"
)
# p_pheno_asso_all_2

# Genetic differentiation versus reproductive isolation.
p_geno_asso_all_2 <- plot_speciation_paper(
  geno_asso_data_all,
  species_meta = species_info,
  x = "distance_geno",
  y = "distance_asso",
  colour = NULL,
  x_label = expression(Genetic~differentiation~(F[ST])),
  y_label = "Prezygotic RI",
  colour_label = NULL,
  label_species_pair = FALSE,
  label_location = FALSE,
  legend_bottom_right = TRUE,
  panel = "all"
)
# p_geno_asso_all_2

# Arrange the three global comparisons vertically and label each panel.
all <- plot_grid(
  p_pheno_geno_all_2,
  p_pheno_asso_all_2,
  p_geno_asso_all_2,
  nrow = 3,
  labels = c("(a)", "(b)", "(c)"),
  label_size = 24
)
# all

# ------------------------------------------------------------
# Within location pairwise relationships
# ------------------------------------------------------------
# Phenotypic divergence versus genetic differentiation.
p_pheno_geno_loc_2 <- plot_speciation_paper(
  pheno_geno_data_location,
  species_meta = species_info,
  x = "distance_pheno",
  y = "distance_geno",
  colour = NULL,
  x_label = "Phenotypic divergence",
  y_label = expression(Genetic~differentiation~(F[ST])),
  colour_label = NULL,
  label_species_pair = FALSE,
  label_location = FALSE,
  legend_bottom_right = FALSE,
  panel = "location"
)
# p_pheno_geno_loc_2

# Phenotypic divergence versus reproductive isolation.
p_pheno_asso_loc_2 <- plot_speciation_paper(
  pheno_asso_data_location,
  species_meta = species_info,
  x = "distance_pheno",
  y = "distance_asso",
  colour = NULL,
  x_label = "Phenotypic divergence",
  y_label = "Prezygotic RI",
  colour_label = NULL,
  label_species_pair = FALSE,
  label_location = FALSE,
  legend_bottom_right = FALSE,
  panel = "location"
)
# p_pheno_asso_loc_2

# Genetic differentiation versus reproductive isolation.
p_geno_asso_loc_2 <- plot_speciation_paper(
  geno_asso_data_location,
  species_meta = species_info,
  x = "distance_geno",
  y = "distance_asso",
  colour = NULL,
  x_label = expression(Genetic~differentiation~(F[ST])),
  y_label = "Prezygotic RI",
  colour_label = NULL,
  label_species_pair = FALSE,
  label_location = FALSE,
  legend_bottom_right = TRUE,
  panel = "location"
)
# p_geno_asso_loc_2

# Arrange the three location-level comparisons vertically.
loc <- plot_grid(
  p_pheno_geno_loc_2,
  p_pheno_asso_loc_2,
  p_geno_asso_loc_2,
  nrow = 3
)
# loc

# ------------------------------------------------------------
# Assemble and save supplementary Figure S22
# ------------------------------------------------------------
# Place the Greater Caribbean and within location correlation panels
# side by side to facilitate comparison between the two.
figureS22 <- ggarrange(
  all,
  loc,
  ncol = 2,
  widths = c(1, 1)
)

ggsave(
  filename = file.path(figure_path, "FigS22_correlations.png"),
  plot = figureS22,
  width = 17,
  height = 22,
  units = "in",
  dpi = 300,
  type = "cairo-png"
)