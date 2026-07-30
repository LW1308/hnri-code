######################################################################
# 0204_candidate_model_fitting.R
# 
# According to 0202(SWE, 5km, 2016-2025), the best structure of random effects is S3T4 in terms of WAIC
# 
# It's not overpassing NB yet, but we still want to see the full picture, which is without super_reporters_binary
# just like NB.
#
# This is a little duplicated with 0202 since in this RESET based on WAIC, S3T4 is chosen again
# If another rdm combination is chosen, e.g. S3T1 by DIC, then 0204 needs running again to gain
# the one without super_reporters_binary in the workflow. In this duplicated situation I choose to use
# the new ones from this script (the ones without inlabru in the end, M2 <- 0203, M1 <- 0204)
#
# which is BYM2 iid according to family Zero-inflated negative binomial.
# 
# ZINB S3T4 (with pop_den as covariates in the extra-zero part)
# two candidates are models of interest, with and without super_reporters_binary
# included in the list of covariates of the mean value linear terms
#
# With super_reporters_binary is already fitted in 0203, it is reused
# pasted into another directory in this script.
# So here we only deal with fitting the one without 
#
#######################################################################
# 1) Loading -------------------------------------------------------------------
library(sf)
library(dplyr)
library(spdep)
library(inlabru)
library(Matrix)
library(INLA)

source("R/utils_io.R") # created to reuse some results.

TAG_COUNTRY <- "SWE"
TAG_RESOLUTION <- "5km"
TAG_TIME <- "2016-2025"

grid_path <- file.path("data/processed/grid_and_counts", TAG_COUNTRY, TAG_RESOLUTION, TAG_TIME)

grid_used <- readRDS(file.path(grid_path, "grid_with_spatial_id.rds"))

grid_spatial_lookup <- readRDS(
  file = file.path(grid_path, "grid_spatial_lookup.rds")
)

model_df <- readRDS(paste0(grid_path, "/model_df_initial_", TAG_COUNTRY, "_", TAG_RESOLUTION, "_", TAG_TIME, ".rds"))

adj_dir <- file.path("data/processed/adjacency", TAG_COUNTRY, TAG_RESOLUTION, TAG_TIME)
dir.create(adj_dir, showWarnings = FALSE, recursive = TRUE)

adj_mat <- read_or_build(
  paste0(adj_dir, "/adjacency_mat.rds"),
  builder = function() {
    nb <- poly2nb(grid_used, queen = TRUE, row.names = as.character(grid_used$spatial_id))
    adj <- nb2mat(nb, style = "B", zero.policy = TRUE)
    Matrix(adj, sparse = TRUE)
  }
)

gc()

output_path <- file.path("outputs/models", TAG_COUNTRY, TAG_RESOLUTION, TAG_TIME)
dir.create(output_path, showWarnings = FALSE, recursive = TRUE)

# 2) Reuse the model fitted in 0203 ---------------------------------------------
# directly from 0203
source_dir <- "logs/second_rdm_comparison/fits" # again, in the future it is better to change 0203's name wrt resolution, etc. 
# currently it is based on SWE 5km 2016-2025
target_dir <- file.path("outputs/models", TAG_COUNTRY, TAG_RESOLUTION, TAG_TIME)

if (!dir.exists(target_dir)) {
  dir.create(target_dir, recursive = TRUE)
}


source_file <- file.path(source_dir, "fit_spatial_bym2_time_iid.rds") # based on 5km SWE 2016-2025. S3T4 is the best, with super_reporters_binary, ZINB
target_file <- file.path(target_dir, "fit_M2_ZINB_S3T4_binary.rds") # output name pattern

if(file.exists(target_file)){
  message("Target file exists, no copy operation has been deployed: ", basename(target_file))
} else {
  file.copy(source_file, target_file)
  message("File copied! ", basename(source_file))
}

# 3) Fitting of the version without super_reporters_binary (M1) ----------------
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

model_df2 <- model_df |>
  mutate(
    log_A = as.numeric(log1p(A_valid_km2)),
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

cmp_M1 <- ~
  Intercept(1) +
  beta_pop_den(pop_den_in, model = "linear") +
  beta_road_den(road_den_in, model = "linear") +
  beta_n2k(n2k_gauss_in, model = "linear") + # This is Gaussian filtered n2k
  beta_pop_road_inter(int_pop_road, model = "linear") +
  area_off(log_A, model = "offset") +
  spatial(spatial_id, model = "bym2", graph = adj_mat) + # bym2 = S3
  time(year, model = "iid") # iid = T4

# S3T4 is the best specification of random effects, based on WAIC of ZINB with 5km SWE 2016-2025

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
  file.path(output_path, "fit_M1_ZINB_S3T4.rds"),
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

message("Model fitting of ZINB family, after second examination, has been finished, random effects S3T4, inlabru version")














































