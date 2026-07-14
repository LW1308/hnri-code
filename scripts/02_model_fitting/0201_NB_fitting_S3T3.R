##############################################################
# 0201_NB_fitting_S3T3.R
#
# This is the model fitting with random effects S3T3
# Fitted model will be saved
# Gaussian kernel with coeff rho = 1, radius = 3 is
# applied to the n2k covariate By default
# Basic preprocessing is the same as 0101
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
# 2) Preprocessing of the covariates --------------------------------------------
model_df2 <- model_df |>
  mutate(
    log_A = log(A_valid_km2),
    pop_den_in = as.numeric(scale(log1p(pop_density))),
    road_den_in = as.numeric(scale(log1p(road_density))),
    n2k_gauss_in = as.numeric(scale(n2k_gauss_log)),
    super_reporters_in = as.numeric(scale(super_reporters)),
    super_reporters_binary = if_else(
      super_reporters == 0,
      0,
      1
    )
  )

# 3) Adjacency matrix ----------------------------------------------------
adj_mat <- read_or_build(
  paste0(adj_dir, "/adjacency_mat.rds"),
  builder = function(){
    nb <- poly2nb(grid_used, queen = TRUE)
    adj <- nb2mat(nb, style = "B", zero.policy = TRUE)
    Matrix(adj, sparse = TRUE)
  }
)
gc()

# 4) Fitting without super_reporters M1 -------------------------------------------------
cmp_M1 <- ~
  Intercept(1) + 
  beta_pop_den(pop_den_in, model = "linear") + 
  beta_road_den(road_den_in, model = "linear") + 
  beta_n2k(n2k_gauss_in, model = "linear") + #This is Gaussian filtered n2k
  beta_pop_road_inter(int_pop_road, model = "linear") + 
  area_off(log_A, model = "offset") + 
  spatial(grid_id, model = "bym2", graph = adj_mat) + #bym2 = S3
  time(year, model = "rw2") #rw2 = T3

obs_M1 <- bru_obs(
  formula = n_events ~ .,
  family = "nbinomial",
  data = model_df2
)

#Global inlabru setting; more threads and stuff

fit_M1 <- read_or_build(
  file.path(output_path, "fit_M1_NB_S3T3.rds"),
  builder = function(){
    bru(
      components = cmp_M1,
      obs_M1, 
      options = list(
        control.compute = list(dic = TRUE, waic = TRUE, cpo = TRUE),
        control.predictor = list(compute = TRUE)
      )
    )
  }
  )
summary(fit_M1)

# 5) Fitting with super_reporters M2 ------------------------------------------
cmp_M2 <- ~
  Intercept(1) + 
  beta_pop_den(pop_den_in, model = "linear") + 
  beta_road_den(road_den_in, model = "linear") + 
  beta_n2k(n2k_gauss_in, model = "linear") + #This is Gaussian filtered n2k
  beta_pop_road_inter(int_pop_road, model = "linear") + 
  beta_dist_entropy(super_reporters_in, model = "linear") +
  area_off(log_A, model = "offset") + 
  spatial(grid_id, model = "bym2", graph = adj_mat) + #bym2 = S3
  time(year, model = "rw2") #rw2 = T3

obs_M2 <- bru_obs(
  formula = n_events ~ .,
  family = "nbinomial",
  data = model_df2
)

fit_M2 <- read_or_build(
  file.path(output_path, "fit_M2_NB_S3T3.rds"),
  builder = function(){
    bru(
      components = cmp_M2,
      obs_M2, 
      options = list(
        control.compute = list(dic = TRUE, waic = TRUE, cpo = TRUE),
        control.predictor = list(compute = TRUE)
      )
    )
  }
)
summary(fit_M2)

gc()

# 5) Fitting with super_reporters_binary, new M2 (here I use M2 again to match up M2 with ZINB)------------------------------------------
cmp_M2 <- ~
  Intercept(1) + 
  beta_pop_den(pop_den_in, model = "linear") + 
  beta_road_den(road_den_in, model = "linear") + 
  beta_n2k(n2k_gauss_in, model = "linear") + #This is Gaussian filtered n2k
  beta_pop_road_inter(int_pop_road, model = "linear") + 
  beta_super_reporters_binary(super_reporters_binary, model = "linear") +
  area_off(log_A, model = "offset") + 
  spatial(grid_id, model = "bym2", graph = adj_mat) + #bym2 = S3
  time(year, model = "rw2") #rw2 = T3

obs_M2 <- bru_obs(
  formula = n_events ~ .,
  family = "nbinomial",
  data = model_df2
)

fit_M2 <- read_or_build(
  file.path(output_path, "fit_M2_NB_S3T3_binary.rds"),
  builder = function(){
    bru(
      components = cmp_M2,
      obs_M2, 
      options = list(
        control.compute = list(dic = TRUE, waic = TRUE, cpo = TRUE),
        control.predictor = list(compute = TRUE)
      )
    )
  }
)
summary(fit_M2)





message("Model fitting of Negative binomial family has been finished, random effects S3T3")








