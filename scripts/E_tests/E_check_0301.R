# This is to verify INLA's exposed value of "size"(size_for_0nbinomial_observations) in negative binomial family
# is an internal (hyper)parameter, that is to say inlabru::generate() gives a limitless internal scale instead of a 
# converted actual >0 scale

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


model_dir <- file.path(
  "outputs/models",
  TAG_COUNTRY,
  TAG_RESOLUTION,
  TAG_TIME
)


# only to see the result of M1
fit_M1 <- readRDS(
  file.path(
    model_dir,
    "fit_M1_ZINB_S3T2.rds"
  )
)

size_internal_test <- inlabru::generate(
  object = fit_M1,
  newdata = model_df2[1, ],
  formula = ~ size_for_0nbinomial_observations,
  n.samples = 100L,
  seed = 123L
)

summary(as.numeric(size_internal_test)) # if true, then it should be around -0.68~-0.61

size_user_test <- exp(
  as.numeric(size_internal_test)
)

summary(size_user_test) # if true, then it should be around 0.50~0.54







.