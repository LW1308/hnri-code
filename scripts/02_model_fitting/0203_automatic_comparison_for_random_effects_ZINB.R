##################################################
# 0203_automatic_comparison_for_random_effects_ZINB.R
#
# THE RESET, S3T4 IS BASED ON THE RESULT OF 0102RESET
# From the new WAIC and DIC from 0202 it can be seen that ZINB does NOT REALLY
# outperforms with S3T4, but what is perhaps the best 
# combination for ZINB? therefore there is a 2nd cycle comparison? 
# I am curious if one combination in this family can perform better than 
# the best one without super_reporters_binary in NB family.
# 
# MAPPING RESET IS APPLIED HERE
#
# This is to generate a comparison to choose among
# all candidates of random effects.  
# The result is based on 5km resolution, 2016-2025
# and all covariates with scale(log1p()) on everything, here 
# super_reporters_binary ARE INCLUDED.

# Pay attention to the used Gaussian filter, here it is based on rho=1 radius=3 
# NegativeBinomial
#
# 0204 will reuse some results from 0203, SO FAR NAMES NOT SPECIFIED BY Resolution etc.
#
# This is for the second round of random effect selection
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

grid_used <- readRDS(file.path(grid_path, "grid_with_spatial_id.rds"))

grid_spatial_lookup <- readRDS(
  file = file.path(grid_path, "grid_spatial_lookup.rds")
)

model_df <- readRDS(paste0(grid_path, "/model_df_initial_", TAG_COUNTRY, "_", TAG_RESOLUTION, "_", TAG_TIME, ".rds"))

adj_dir <- file.path("data/processed/adjacency", TAG_COUNTRY, TAG_RESOLUTION, TAG_TIME)
dir.create(adj_dir, showWarnings = FALSE, recursive = TRUE)

# 2) Preprocessing of the covariates -----------------------------------
model_df2 <- model_df |>
  mutate(
    log_A = log1p(A_valid_km2),
    pop_den_in = as.numeric(scale(log1p(pop_density))),
    road_den_in = as.numeric(scale(log1p(road_density))),
    # Here the Gaussian filtered is used
    n2k_gauss_in = as.numeric(scale(n2k_gauss_log)),
    super_reporters_binary = if_else(
      super_reporters == 0,
      0,
      1
    )
  )

model_df2 <- model_df2 |>
  dplyr::left_join(
    grid_spatial_lookup,# adding spatial_id
    by = "grid_id"
  )



# 3) Adjacency matrix ------------------------------------------------
adj_mat <- read_or_build(
  paste0(adj_dir, "/adjacency_mat.rds" ),
  builder = function(){
    nb <- poly2nb(grid_used, queen = TRUE, row.names = as.character(grid_used$spatial_id))
    adj <- nb2mat(nb, style = "B", zero.policy = TRUE)
    Matrix(adj, sparse = TRUE)
  }
)
gc()

# 4) Automatic comparison of spatial/time random effects -------------------------------
# Candidate model settings
spatial_models <- c("besag", "bym", "bym2")
time_models <- c("ar1", "rw1", "rw2", "iid")


model_grid <- expand.grid(
  spatial_model = spatial_models,
  time_model = time_models,
  stringsAsFactors = FALSE
) # a "grid" of models

out_dir <- file.path("logs", "second_rdm_comparison") # storing the second random effect comparison results(everything) in a temporary dir
fit_dir <- file.path(out_dir, "fits") # solidify the fitting results

dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
dir.create(fit_dir, showWarnings = FALSE, recursive = TRUE)

obs_M <- bru_obs(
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

# A small helper function to safely extract DIC / WAIC
extract_model_scores <- function(fit) {
  data.frame(
    DIC = if (!is.null(fit$dic$dic)) fit$dic$dic else NA_real_,
    DIC_p_eff = if (!is.null(fit$dic$p.eff)) fit$dic$p.eff else NA_real_,
    WAIC = if (!is.null(fit$waic$waic)) fit$waic$waic else NA_real_,
    WAIC_p_eff = if (!is.null(fit$waic$p.eff)) fit$waic$p.eff else NA_real_
  )
}

# Store results here
results_list <- vector("list", nrow(model_grid))

for (i in seq_len(nrow(model_grid))) {
  
  spatial_i <- model_grid$spatial_model[i]
  time_i <- model_grid$time_model[i]
  
  message("--------------------------------------------------")
  message("Fitting model ", i, " / ", nrow(model_grid))
  message("Spatial: ", spatial_i, " | Time: ", time_i)
  
  # Build model formula dynamically
  cmp_M <- eval(bquote(
    ~ Intercept(1) +
      beta_pop_den(pop_den_in, model = "linear") +
      beta_road_den(road_den_in, model = "linear") +
      beta_n2k(n2k_gauss_in, model = "linear") +
      beta_pop_road_inter(int_pop_road, model = "linear") +
      beta_super_reporters_binary(super_reporters_binary, model = "linear") +
      area_off(log_A, model = "offset") +
      spatial(spatial_id, model = .(spatial_i), graph = adj_mat) +
      time(year, model = .(time_i))
  ))
  
  start_time <- Sys.time()
  
  fit_result <- tryCatch({
    
    fit_M <- bru(
      components = cmp_M,
      obs_M,
      options = list(
        control.compute = list(
          dic = TRUE,
          waic = TRUE,
          cpo = TRUE
        ),
        control.predictor = list(
          compute = TRUE
        )
      )
    )
    
    end_time <- Sys.time()
    
    scores <- extract_model_scores(fit_M)
    
    # Optional: save the full model object for later inspection
    fit_file <- file.path(
      fit_dir,
      paste0("fit_spatial_", spatial_i, "_time_", time_i, ".rds")
    )
    
    saveRDS(fit_M, fit_file)
    
    data.frame(
      spatial_model = spatial_i,
      time_model = time_i,
      status = "success",
      scores,
      runtime_minutes = as.numeric(difftime(end_time, start_time, units = "mins")),
      fit_file = fit_file,
      error_message = NA_character_
    )
    
  }, error = function(e) {
    
    end_time <- Sys.time()
    
    data.frame(
      spatial_model = spatial_i,
      time_model = time_i,
      status = "failed",
      DIC = NA_real_,
      DIC_p_eff = NA_real_,
      WAIC = NA_real_,
      WAIC_p_eff = NA_real_,
      runtime_minutes = as.numeric(difftime(end_time, start_time, units = "mins")),
      fit_file = NA_character_,
      error_message = conditionMessage(e)
    )
    
  })
  
  results_list[[i]] <- fit_result
  
  # Save intermediate results after every model
  comparison_so_far <- dplyr::bind_rows(results_list)
  
  write.csv(
    comparison_so_far,
    file = file.path(out_dir, "comparison_DIC_WAIC_intermediate.csv"),
    row.names = FALSE
  )
}

# Combine final results
comparison_results <- dplyr::bind_rows(results_list)

# Rank models: smaller DIC / WAIC is better
comparison_results <- comparison_results |>
  dplyr::arrange(WAIC, DIC)

# Save final results
write.csv(
  comparison_results,
  file = file.path(out_dir, "comparison_DIC_WAIC_final.csv"),
  row.names = FALSE
)

saveRDS(
  comparison_results,
  file = file.path(out_dir, "comparison_DIC_WAIC_final.rds")
)

print(comparison_results)
























