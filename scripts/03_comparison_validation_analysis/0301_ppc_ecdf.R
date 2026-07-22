################################################################
# 0301_ppc_ecdf.R
# This is for posterior predictive ECDF comparison. 
#
# This script is to generate the ecdf of observed and model-fitted
# count data. This is a way of model comparison.
#
# By default 100 sets of simulated observation report counts are
# generated based on 100 sets of (hyper)parameters (JOINTLY) drawn from 
# posterior distribution approximated by the models.
#
#################################################################
suppressPackageStartupMessages({
  library(dplyr)
  library(inlabru)
  library(ggplot2)
})

source("R/utils_io.R")
source("R/utils_ppc_ecdf.R")

# 1) Tags and parameters ---------------------------------------------

TAG_COUNTRY <- "SWE"
TAG_RESOLUTION <- "5km"
TAG_TIME <- "2016-2025"

N_DRAWS <- 100L
PPC_SEED <- 20260722L
ECDF_CUTOFF <- 20L


# 2) Paths -----------------------------------------------------------

output_dir <- file.path(
  "data/processed/model_checks",
  TAG_COUNTRY,
  TAG_RESOLUTION,
  TAG_TIME
)

figure_dir <- file.path(
  "outputs/figures/ecdf",
  TAG_COUNTRY,
  TAG_RESOLUTION,
  TAG_TIME
)

dir.create(
  output_dir,
  recursive = TRUE,
  showWarnings = FALSE
)

dir.create(
  figure_dir,
  recursive = TRUE,
  showWarnings = FALSE
)


# 3) Data ------------------------------------------------------------

grid_path <- file.path(
  "data/processed/grid_and_counts",
  TAG_COUNTRY,
  TAG_RESOLUTION,
  TAG_TIME
)

model_df <- readRDS(
  file.path(
    grid_path,
    paste0(
      "model_df_initial_",
      TAG_COUNTRY, "_",
      TAG_RESOLUTION, "_",
      TAG_TIME,
      ".rds"
    )
  )
)

model_df2 <- model_df |>
  dplyr::mutate(
    log_A = as.numeric(log1p(A_valid_km2)),
    pop_den_in = as.numeric(scale(log1p(pop_density))),
    road_den_in = as.numeric(scale(log1p(road_density))),
    n2k_gauss_in = as.numeric(scale(n2k_gauss_log)),
    super_reporters_binary = dplyr::if_else(
      super_reporters == 0,
      0,
      1
    )
  )


# 4) Fitted models ---------------------------------------------------

model_dir <- file.path(
  "outputs/models",
  TAG_COUNTRY,
  TAG_RESOLUTION,
  TAG_TIME
)

fit_M1 <- readRDS(
  file.path(
    model_dir,
    "fit_M1_ZINB_S3T2.rds"
  )
)

fit_M2 <- readRDS(
  file.path(
    model_dir,
    "fit_M2_ZINB_S3T2_binary.rds"
  )
)

# 5) Validate data -----------------------------------------------------

validate_unit_data(
  newdata = model_df2,
  id_cols = c("year", "grid_id"),
  response_col = "n_events"
)





















