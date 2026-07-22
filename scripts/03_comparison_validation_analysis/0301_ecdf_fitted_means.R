################################################################
# 0301_ecdf_fitted_means.R
# 
# This script is to generate the ecdf of observed and model-fitted
# count data. This is a way of model comparison.
#
#################################################################
# 1) Loading ---------------------------------------

suppressPackageStartupMessages({
  library(dplyr)
  library(inlabru)
  library(ggplot2)
})

source("R/utils_io.R")
source("R/utils_ecdf_modelcheck.R")

TAG_COUNTRY <- "SWE"
TAG_RESOLUTION <- "5km"
TAG_TIME <- "2016-2025"

# this is for the output of the generated samples of posterior means
output_dir <- file.path("data/processed/model_checks", TAG_COUNTRY, TAG_RESOLUTION, TAG_TIME)

figure_dir <- file.path("outputs/figures/ecdf", TAG_COUNTRY, TAG_RESOLUTION, TAG_TIME)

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

grid_path <- file.path("data/processed/grid_and_counts", TAG_COUNTRY, TAG_RESOLUTION, TAG_TIME)
grid_used <- readRDS(paste0(grid_path, "/grid_valid_no_lakes_", TAG_COUNTRY, "_", TAG_RESOLUTION, "_", "EPSG3006.rds"))

model_df <- readRDS(paste0(grid_path, "/model_df_initial_", TAG_COUNTRY, "_", TAG_RESOLUTION, "_", TAG_TIME, ".rds"))
adj_dir <- file.path("data/processed/adjacency", TAG_COUNTRY, TAG_RESOLUTION, TAG_TIME)
dir.create(adj_dir, showWarnings = FALSE, recursive = TRUE)
  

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


# fitted models
fit_M1 <- readRDS(paste0("outputs/models/",TAG_COUNTRY,"/", TAG_RESOLUTION,"/", TAG_TIME, "/fit_M1_ZINB_S3T2.rds"))
fit_M2 <- readRDS(paste0("outputs/models/",TAG_COUNTRY,"/", TAG_RESOLUTION,"/", TAG_TIME, "/fit_M2_ZINB_S3T2_binary.rds"))


# 2) Model specification --------------------------------
model_specs <- list(
  
  M1 = list(
    fit = fit_M1,
    mean_formula = ~ exp(
      Intercept +
      beta_pop_den +
      beta_road_den +
      beta_n2k +
      beta_pop_road_inter +
      area_off +
      spatial +
      time
    )
  ),
  
  M2 = list(
    fit = fit_M2,
    mean_formula = ~ exp(
      Intercept +
        beta_pop_den +
        beta_road_den +
        beta_n2k +
        beta_pop_road_inter +
        beta_super_reporters_binary +
        area_off +
        spatial +
        time
    )
  )
)

validate_unit_data(
  newdata = model_df2,
  id_cols = c("year", "grid_id"),
  response_col = "n_events"
)

# 3) Generate 100 posterior draws for each model ----------------------------

mean_draws <- read_or_build(
  path = file.path(
    output_dir,
    "posterior_fitted_mean_draws.rds"
  ),
  builder = function() {
    generate_mean_draws_all_models(
      model_specs = model_specs,
      newdata = model_df2,
      n_draws = 100L,
      seed = 20260722L,
      id_cols = c("year", "grid_id")
    )
  }
)

# 4) Observed values ecdf prepaation ------------------------

observed_ecdf <- prepare_observed_ecdf_data(
  newdata = model_df,
  model_names = names(model_specs),
  response_col = "n_events",
  id_cols = c("year", "grid_id")
)

# 5) Plot -------------------------------------------
ECDF_CUTOFF <- 20

p_ecdf <- plot_mean_ecdf_comparison(
  mean_draws = mean_draws,
  observed_data = observed_ecdf,
  x_cutoff = ECDF_CUTOFF,
  free_x = FALSE #use the same x axis -> choose FALSE
)

print(p_ecdf)

# 6) Saving ------------------------------------------

ggplot2::ggsave(
  filename = file.path(
    figure_dir,
    paste0("ecdf_observed_vs_fitted_means_cutoff_",ECDF_CUTOFF,".png")
  ),
  plot = p_ecdf,
  width = 10,
  height = 6,
  dpi = 300
)








