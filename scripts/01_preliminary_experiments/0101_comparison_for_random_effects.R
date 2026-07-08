##################################################
# 0101_comparison_for_random_effects.R
#
# This is to generate a comparison to choose among
# all candidates of random effects.  
# The result is based on 5km resolution, 2016-2025
# and all covariates with scale(log1p()) on everything, but 
# super_reporters are not included. (interaction no these processing).

# Pay attention to the used Gaussian filter, here it is based on rho=1 radius=3 
# NegativeBinomial
#
# PS: inlabru will not automatically do z-score 
# to covariates input
#################################################

# 1) Loading --------------------------------------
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

grid_used <- readRDS(paste0(grid_path, "/grid_valid_no_lakes_", TAG_COUNTRY, "_", TAG_RESOLUTION, "_", "EPSG3006.rds"))

model_df <- readRDS(paste0(grid_path, "/model_df_initial_", TAG_COUNTRY, "_", TAG_RESOLUTION, "_", TAG_TIME, ".rds"))

adj_dir <- file.path("data/processed/adjacency", TAG_COUNTRY, TAG_RESOLUTION, TAG_TIME)
dir.create(adj_dir, showWarnings = FALSE, recursive = TRUE)

# 2) Preprocessing of the covariates -----------------------------------
model_df2 <- model_df |>
  mutate(
    log_A = log(A_valid_km2),
    pop_den_in = as.numeric(scale(log1p(pop_density))),
    road_den_in = as.numeric(scale(log1p(road_density))),
    # Here the Gaussian filtered is used
    n2k_gauss_in = as.numeric(scale(n2k_gauss_log)),
  )

# 3) Adjacency matrix ------------------------------------------------
adj_mat <- read_or_build(
  paste0(adj_dir, "/adjacency_mat.rds" ),
  builder = function(){
    nb <- poly2nb(grid_used, queen = TRUE)
    adj <- nb2mat(nb, style = "B", zero.policy = TRUE)
    Matrix(adj, sparse = TRUE)
  }
)
gc()

# 4) Setting up the model for the preliminary examination -------------------------------
# Manually setting up and comparison
# Keep repeating 4) with different configurations to obtain different result of each combination 
# Here results are manually recorded in the logs/MANUAL_log_0101.txt

cmp_M <- ~
  Intercept(1) + 
  beta_pop_den(pop_den_in, model = "linear") + 
  beta_road_den(road_den_in, model = "linear") + 
  beta_n2k(n2k_gauss_in, model = "linear") + #This is Gaussian filtered n2k
  beta_pop_road_inter(int_pop_road, model = "linear") + 
  area_off(log_A, model = "offset") + 
  spatial(grid_id, model = "besag", graph = adj_mat) + #besag/bym/bym2
  time(year, model = "ar1") #ar1/rw1/rw2/iid

obs_M <- bru_obs(
  formula = n_events ~ .,
  family = "nbinomial",
  data = model_df2
)

#Global inlabru setting; more threads and stuff

fit_M <- bru(
  components = cmp_M,
  obs_M, 
  options = list(
    control.compute = list(dic = TRUE, waic = TRUE, cpo = TRUE),
    control.predictor = list(compute = TRUE)
  )
)
summary(fit_M)

# In the following experiments S3T2 is selected. For both with and without super_reporters









