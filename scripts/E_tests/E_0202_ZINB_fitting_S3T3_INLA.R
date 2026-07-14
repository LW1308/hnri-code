##############################################################
# 0202_ZINB_fitting_S3T3.R
#
# THIS IS THE ATTEMPT THROUGH INLA DIRECTLY
###############################################################
###############data:image/png;base64,iVBORw0KGgoAAAANSUhEUgAAABIAAAASCAYAAABWzo5XAAAAWElEQVR42mNgGPTAxsZmJsVqQApgmGw1yApwKcQiT7phRBuCzzCSDSHGMKINIeDNmWQlA2IigKJwIssQkHdINgxfmBBtGDEBS3KCxBc7pMQgMYE5c/AXPwAwSX4lV3pTWwAAAABJRU5ErkJggg==#################################################
# This is the model fitting with random effects S3T3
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


# 1) Loading -----------------------------------------
suppressPackageStartupMessages(
  {
    library(sf)
    library(dplyr)
    library(spdep)
    library(INLA)
    library(Matrix)
    library(tidyr)
    library(ggplot2)
  }
)

source("R/utils_io.R")

TAG_COUNTRY <- "SWE"
TAG_RESOLUTION <- "5km"
TAG_TIME <- "2016-2025"

grid_path <- file.path(
  "data/processed/grid_and_counts",
  TAG_COUNTRY,
  TAG_RESOLUTION,
  TAG_TIME
)

grid_used <- readRDS(
  paste0(
    grid_path,
    "/grid_valid_no_lakes_",
    TAG_COUNTRY,
    "_",
    TAG_RESOLUTION,
    "_",
    "EPSG3006.rds"
  )
)

model_df <- readRDS(
  paste0(
    grid_path,
    "/model_df_initial_",
    TAG_COUNTRY,
    "_",
    TAG_RESOLUTION,
    "_",
    TAG_TIME,
    ".rds"
  )
)

adj_dir <- file.path(
  "data/processed/adjacency",
  TAG_COUNTRY,
  TAG_RESOLUTION,
  TAG_TIME
)

dir.create(adj_dir, showWarnings = FALSE, recursive = TRUE)

output_path <- file.path(
  "outputs/models",
  TAG_COUNTRY,
  TAG_RESOLUTION,
  TAG_TIME
)

dir.create(output_path, showWarnings = FALSE, recursive = TRUE)

# 1.1) Check INLA family -----------------------------------------

message("INLA version:")
print(INLA::inla.version())

if (!("0nbinomial" %in% names(INLA::inla.models()$likelihood))) {
  stop(
    "family = '0nbinomial' is not available. ",
    "Please use the INLA testing version on the server. For example 26.06.08"
  )
}

# 2) Preprocessing of the covariates --------------------------------------------
model_df2 <- model_df |>
  mutate(
    log_A = log(A_valid_km2),
    
    # This variable will be used in both:
    #   1) NB mean part
    #   2) extra-zero part
    pop_den_in = as.numeric(scale(log1p(pop_density))),
    
    road_den_in = as.numeric(scale(log1p(road_density))),
    n2k_gauss_in = as.numeric(scale(n2k_gauss_log)),
    spatial_id = match(grid_id, grid_used$grid_id), # adapted for base INLA, adj_mat and grid_used should have same row order
    year_id = as.integer(factor(year, levels = sort(unique(year)))), # safer temporal index for rw2
    super_reporters_in = as.numeric(scale(super_reporters)),
    super_reporters_binary = if_else(
      super_reporters == 0,
      0,
      1
    ) # changed into a binary input 0 or everything else -> 1
  )


# 3) Adjacency matrix ----------------------------------------------------
adj_mat <- read_or_build(
  paste0(adj_dir, "/adjacency_mat.rds"),
  builder = function() {
    nb <- poly2nb(grid_used, queen = TRUE)
    adj <- nb2mat(nb, style = "B", zero.policy = TRUE)
    Matrix(adj, sparse = TRUE)
  }
)

gc()

# 4) Fitting without super_reporters M1 ---------------------------------

# NB mean part:
#   log(mu_i) =
#     Intercept +
#     beta_pop_den * pop_den_in +
#     beta_road_den * road_den_in +
#     beta_n2k * n2k_gauss_in +
#     beta_pop_road_inter * int_pop_road +
#     log_A +
#     spatial BYM2 +
#     time RW2
#
# Extra-zero part:
#   logit(pi_i) = gamma_0 + gamma_1 * pop_den_in

formula_M1 <- INLA::inla.mdata(
  cbind(n_events, 1),
  cbind(1, pop_den_in)
) ~
  1 +
  pop_den_in +
  road_den_in +
  n2k_gauss_in +
  int_pop_road +
  offset(log_A) +
  f(spatial_id, model = "bym2", graph = adj_mat) +
  f(year_id, model = "rw2")


fit_M1 <- read_or_build(
  file.path(output_path, "fit_M1_ZINB_S3T3_INLA.rds"),
  builder = function() {
    INLA::inla(
      formula = formula_M1,
      family = "0nbinomial",
      data = model_df2,
      control.family = list(
        link.simple = "logit",
        variant = 0
      ),
      control.compute = list(
        dic = TRUE,
        waic = TRUE,
        cpo = TRUE,
        config = TRUE
      ),
      control.predictor = list(
        compute = TRUE
      )
    )
  }
)

summary(fit_M1)

# 5) Fitting with super_reporters M2 ------------------------------------------
#
# NB mean part:
#   same as M1, plus super_reporters_in
#
# Extra-zero part:
#   logit(pi_i) = gamma_0 + gamma_1 * pop_den_in

formula_M2 <- INLA::inla.mdata(
  cbind(n_events, 1),
  cbind(1, pop_den_in)
) ~
  1 +
  pop_den_in +
  road_den_in +
  n2k_gauss_in +
  int_pop_road +
  super_reporters_binary +
  offset(log_A) +
  f(spatial_id, model = "bym2", graph = adj_mat) +
  f(year_id, model = "rw2")

fit_M2 <- read_or_build(
  file.path(output_path, "fit_M2_ZINB_S3T3_INLA.rds"),
  builder = function() {
    INLA::inla(
      formula = formula_M2,
      family = "0nbinomial",
      data = model_df2,
      control.family = list(
        link.simple = "logit",
        variant = 0
      ),
      control.compute = list(
        dic = TRUE,
        waic = TRUE,
        cpo = TRUE,
        config = TRUE
      ),
      control.predictor = list(
        compute = TRUE
      )
    )
  }
)

summary(fit_M2)

# 6) Save text summaries -------------------------------------------------

sink(file.path(output_path, "summary_M1_ZINB_S3T3_INLA.txt"))
cat("M1 ZINB S3T3 INLA\n\n")
cat("INLA version:\n")
print(INLA::inla.version())
cat("\nModel summary:\n")
print(summary(fit_M1))
cat("\nFixed effects:\n")
print(fit_M1$summary.fixed)
cat("\nRandom effects, grid_id:\n")
print(head(fit_M1$summary.random$grid_id))
cat("\nRandom effects, year:\n")
print(fit_M1$summary.random$year)
cat("\nHyperparameters:\n")
print(fit_M1$summary.hyperpar)

sink()

sink(file.path(output_path, "summary_M2_ZINB_S3T3_INLA.txt"))
cat("M2 ZINB S3T3 INLA\n\n")
cat("INLA version:\n")
print(INLA::inla.version())
cat("\nModel summary:\n")
print(summary(fit_M2))
cat("\nFixed effects:\n")
print(fit_M2$summary.fixed)
cat("\nRandom effects, grid_id:\n")
print(head(fit_M2$summary.random$grid_id))
cat("\nRandom effects, year:\n")
print(fit_M2$summary.random$year)
cat("\nHyperparameters:\n")
print(fit_M2$summary.hyperpar)

sink()

gc()

message("Model fitting of ZINB family has been finished, random effects S3T3, INLA version")




