#!/usr/bin/env Rscript
# by: Floriane Coulmance: 02/10/2020
#
# PURPOSE
# Run the NewHybrids software to estimate hybrid class membership
# from genetic data.
# The script retrieves the input folder path from the command-line
# arguments and runs NewHybrids with the specified burn-in and
# sampling parameters using parallelnewhybrid.
#
# USAGE
# Run through the project workflow or directly with:
#   Rscript newhybrids.R <folder_path>
#___________________________________________________________________


# Start with a clean R environment
rm(list = ls())


# Load the package required to run NewHybrids in parallel
library(parallelnewhybrid)


# ############################
# CONFIG
# ############################
# Define the input directory containing the data to be analysed.
# The NewHybrids software installation path and analysis parameters
# are specified directly in the software execution call.

# ============================================================
# Parse command line arguments from Snakemake
# ============================================================
args = commandArgs(trailingOnly=FALSE)

# ============================================================
# Input location:
# - folder_path: directory containing the data to be analysed
# ============================================================
# Paths passed from Snakemake
# ============================================================
folder_path <- as.character(args[1]) # Path to mean coverage data table
# print(folder_path)


# ############################
# RUN NEWHYBRIDS
# ############################
# Run the NewHybrids software using the parallelnewhybrid package.
# Specify the software installation directory and the parameters
# controlling the burn-in and the number of sampling sweeps.
parallelnh_LINUX(folder.data = folder_path,
                 where.NH = "/gss/work/doau0129/software/newhybrids/",
                 burnin = 1000000,
                 sweeps = 10000000)
