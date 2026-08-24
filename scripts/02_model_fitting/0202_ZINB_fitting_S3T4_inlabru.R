##############################################################
# 0202_ZINB_fitting_S3T4.R
#
# THE RESET, S3T4 IS BASED ON THE RESULT OF 0102RESET
#
# THIS IS THE ATTEMPT THROUGH INLABRU
###############################################################
################################################################
# This is the model fitting with random effects S3T4
# Fitted model will be saved
# Gaussian kernel with coeff rho = 1, radius = 3 is
# applied to the n2k covariate By default
# Basic preprocessing is the same as 0101
#
# ZINB here is achieved by a 'new' feature of INLA, 
# called 0inflated models, introduction is in 
# https://www.inla.r-inla-download.org/r-inla.org/doc/likelihood/0inflated.pdf
# FOR THIS REASON INLA NEEDS UPDATING TO THE TESTING VERSION
# HERE IN THE STUDY IT IS CHOSEN AS 26.06.08
# THE LATEST INLA STABLE VERSION INLA 25.10.19 does not support this feature

#
# The covariate used in the extra zero part is specified as
# intercept + pop_den_in
#
# Since NB is chosen through the comparison based on 5km, this is not needed for 10km resolution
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
TAG_RESOLUTION <- "10km"
TAG_TIME <- "2016-2025"

grid_path <- file.path("data/processed/grid_and_counts", TAG_COUNTRY, TAG_RESOLUTION, TAG_TIME)
grid_used <- readRDS(file.path(grid_path, "grid_with_spatial_id.rds"))

grid_spatial_lookup <- readRDS(
  file = file.path(grid_path, "grid_spatial_lookup.rds")
)

model_df <- readRDS(paste0(grid_path, "/model_df_initial_", TAG_COUNTRY, "_", TAG_RESOLUTION, "_", TAG_TIME, ".rds"))
adj_dir <- file.path("data/processed/adjacency", TAG_COUNTRY, TAG_RESOLUTION, TAG_TIME)
dir.create(adj_dir, showWarnings = FALSE, recursive = TRUE)

output_path <- file.path("outputs/models", TAG_COUNTRY, TAG_RESOLUTION, TAG_TIME)
dir.create(output_path, showWarnings = FALSE, recursive = TRUE)

model_df2 <- model_df |>
  mutate(
    log_A = as.numeric(log(A_valid_km2)),
    pop_den_in = as.numeric(scale(log1p(pop_density))), #used in both NB part and extra zero part
    road_den_in = as.numeric(scale(log1p(road_density))),
    n2k_gauss_in = as.numeric(scale(n2k_gauss_log)),
    #super_reporters_in = as.numeric(scale(super_reporters))
    super_reporters_binary = if_else(
      super_reporters == 0,
      0, 
      1
    ) # now this is the binary super reporters, 0 is 0, otherwise 1.
  )

model_df2 <- model_df2 |>
  dplyr::left_join(
    grid_spatial_lookup,# adding spatial_id
    by = "grid_id"
  )

cat("INLA version:\n")
print(INLA::inla.version()) #need to be 26.06.08 or later to support 0nbinomial
if (!("0nbinomial" %in% names(INLA::inla.models()$likelihood))) {
  stop("family = '0nbinomial' is not available. Use INLA testing on the server.")
}


# 2) Adjacency matrix setting ----------------------------------------------------
adj_mat <- read_or_build(
  paste0(adj_dir, "/adjacency_mat.rds"),
  builder = function() {
    nb <- poly2nb(grid_used, queen = TRUE, row.names = as.character(grid_used$spatial_id))
    adj <- nb2mat(nb, style = "B", zero.policy = TRUE)
    Matrix(adj, sparse = TRUE)
  }
)

gc()

# 3) Fitting without super_reporters M1 ------------------------------
# NB mean part:
#   log(mu_i) =
#     Intercept +
#     beta_pop_den * pop_den_in +
#     beta_road_den * road_den_in +
#     beta_n2k * n2k_gauss_in +
#     beta_pop_road_inter * int_pop_road +
#     log_A +
#     spatial(grid_id) +
#     time(year)
#
# Extra-zero part:
#   logit(pi_i) = gamma_0 + gamma_1 * pop_den_in

cmp_M1 <- ~
  Intercept(1) +
  beta_pop_den(pop_den_in, model = "linear") +
  beta_road_den(road_den_in, model = "linear") +
  beta_n2k(n2k_gauss_in, model = "linear") + # This is Gaussian filtered n2k
  beta_pop_road_inter(int_pop_road, model = "linear") +
  area_off(log_A, model = "offset") +
  spatial(spatial_id, model = "bym2", graph = adj_mat) + # bym2 = S3
  time(year, model = "iid") # iid = T4

obs_M1 <- bru_obs(
  formula =
    INLA::inla.mdata(
      cbind(n_events, 1),
      cbind(1, pop_den_in)
    ) ~ .,
  family = "0nbinomial",
  data = model_df2,
  control.family = list(
    link.simple = "logit",
    variant = 0
  )
)

fit_M1 <- read_or_build(
  file.path(output_path, "fit_M1_ZINB_S3T4_inlabru.rds"),
  builder = function() {
    bru(
      components = cmp_M1,
      obs_M1,
      options = list(
        control.compute = list(
          dic = TRUE,
          waic = TRUE,
          cpo = TRUE,
          config = TRUE
        ),
        control.predictor = list(compute = TRUE)
      )
    )
  }
)

summary(fit_M1)



# 4) Fitting with super_reporters M2 ------------------------------------------
#
# NB mean part:
#   same as M1, plus beta_dist_entropy * super_reporters_in
#
# Extra-zero part:
#   logit(pi_i) = gamma_0 + gamma_1 * pop_den_in

cmp_M2 <- ~
  Intercept(1) +
  beta_pop_den(pop_den_in, model = "linear") +
  beta_road_den(road_den_in, model = "linear") +
  beta_n2k(n2k_gauss_in, model = "linear") + # This is Gaussian filtered n2k
  beta_pop_road_inter(int_pop_road, model = "linear") + 
#  beta_dist_entropy(super_reporters_in, model = "linear") + 
  beta_super_reporters_binary(super_reporters_binary, model = "linear") +
  area_off(log_A, model = "offset") +
  spatial(spatial_id, model = "bym2", graph = adj_mat) + # bym2 = S3
  time(year, model = "iid") # iid = T4 

obs_M2 <- bru_obs(
  formula =
    INLA::inla.mdata(
      cbind(n_events, 1),
      cbind(1, pop_den_in)
    ) ~ ., # 2 predictor source: 1st ~ . means all components defined; 2nd simple predictor (1,pop_den_in\?)
  family = "0nbinomial",
  data = model_df2,
  control.family = list(
    link.simple = "logit",
    variant = 0
  )
)

fit_M2 <- read_or_build(
  file.path(output_path, "fit_M2_ZINB_S3T4_inlabru.rds"),
  builder = function() {
    bru(
      components = cmp_M2,
      obs_M2,
      options = list(
        control.compute = list(
          dic = TRUE,
          waic = TRUE,
          cpo = TRUE,
          config = TRUE
        ),
        control.predictor = list(compute = TRUE)
      )
    )
  }
)

summary(fit_M2)

# 5) save text summaries --------------------------
sink(file.path(output_path, "summary_M1_ZINB_S3T4_inlabru.txt"))
cat("M1 ZINB S3T4 inlabru\n\n")
cat("INLA version:\n")
print(INLA::inla.version())
cat("\nModel summary:\n")
print(summary(fit_M1))
cat("\nFixed effects:\n")
print(fit_M1$summary.fixed)
cat("\nHyperparameters:\n")
print(fit_M1$summary.hyperpar)

sink()

sink(file.path(output_path, "summary_M2_ZINB_S3T4_inlabru.txt"))
cat("M2 ZINB S3T4 inlabru\n\n")
cat("INLA version:\n")
print(INLA::inla.version())
cat("\nModel summary:\n")
print(summary(fit_M2))
cat("\nFixed effects:\n")
print(fit_M2$summary.fixed)
cat("\nHyperparameters:\n")
print(fit_M2$summary.hyperpar)

sink()

gc()

message("Model fitting of ZINB family has been finished, random effects S3T4, inlabru version")



































