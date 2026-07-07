##############################################################
# 0202_ZINB_fitting_S3T2.R
#
# This is the model fitting with random effects S3T2
# Fitted model will be saved
# Gaussian kernel with coeff rho = 1, radius = 3 is
# applied to the n2k covariate By default
# Basic preprocessing is the same as 0101
#
# ZINB here is achieved by a 'new' feature of INLA, 
# called 0inflated models, introduction is in 
# https://www.inla.r-inla-download.org/r-inla.org/doc/likelihood/0inflated.pdf
# FOR THIS REASON INLA NEEDS UPDATING TO THE TESTING VERSION
# THE LATEST INLA STABLE VERSION INLA 25.10.19 does not support this feature

#
# The covariate used in the extra zero part is specified as
# intercept + pop_den
#
###############################################################

# 1) Loading -----------------------------------------
suppressPackageStartupMessages(
  {  library(sf)
    library(dplyr)
    library(spdep)
    library(INLA)
    library(inlabru)
    library(Matrix)
    library(tidyr)
    library(ggplot2)
    
  }
)

source("R/utils_io.R")
TAG_COUNTRY <- "SWE"
TAG_RESOLUTION <- "5km"
TAG_TIME <- "2016-2025"

grid_path <- file.path("data/processed/grid_and_counts", TAG_COUNTRY, TAG_RESOLUTION, TAG_TIME)
grid_used <- readRDS(paste0(grid_path, "/grid_valid_no_lakes_", TAG_COUNTRY, "_", TAG_RESOLUTION, "_", "EPSG3006.rds"))

model_df <- readRDS(paste0(grid_path, "/model_df_initial_", TAG_COUNTRY, "_", TAG_RESOLUTION, "_", TAG_TIME, ".rds"))
adj_dir <- file.path("data/processed/adjacency", TAG_COUNTRY, TAG_RESOLUTION, TAG_TIME)
dir.create(adj_dir, showWarnings = FALSE, recursive = TRUE)

output_path <- file.path("outputs/models", TAG_COUNTRY, TAG_RESOLUTION, TAG_TIME)
dir.create(output_path, showWarnings = FALSE, recursive = TRUE)



