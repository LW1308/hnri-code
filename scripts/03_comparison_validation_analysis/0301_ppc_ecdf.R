################################################################
# 0301_ppc_ecdf.R
# RESET FOR MAPPING (spatial_id)
# This is for posterior predictive ECDF comparison. FOR ZINB FAMILY here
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

grid_used <- readRDS(file.path(grid_path, "grid_with_spatial_id.rds"))

grid_spatial_lookup <- readRDS(
  file = file.path(grid_path, "grid_spatial_lookup.rds")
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
model_df2 <- model_df2 |>
  dplyr::left_join(
    grid_spatial_lookup,# adding spatial_id
    by = "grid_id"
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
    "fit_M1_ZINB_S3T4.rds"
  )
)

fit_M2 <- readRDS(
  file.path(
    model_dir,
    "fit_M2_ZINB_S3T4_binary.rds"
  )
)

# 5) Validate data -----------------------------------------------------

validate_unit_data(
  newdata = model_df2,
  id_cols = c("year", "grid_id"),
  response_col = "n_events"
)

gc()
# 6) Model specific posterior predictive formulas ---------------------------
#
# THESE FORMULAS MUST REPRODUCE THE EXACT 0nbinomial LIKELIHOOD
# USED WHEN EACH MODEL WAS FITTED

replicate_formula_M1 <- ~ {
  eta_count <- (
    Intercept +
      beta_pop_den +
      beta_road_den +
      beta_n2k +
      beta_pop_road_inter +
      area_off +
      spatial +
      time
  ) # eta here is the linear terms
  
  # mean of negative binomial component
  mu <- exp(eta_count)
  
  # linear predictor of the extra zero component
  eta_zero <- (
    beta0_for_0nbinomial_observations +
      beta1_for_0nbinomial_observations + pop_den_in
  )
  
  # probability of entering the extra zero component
  zero_probability <- stats::plogis(eta_zero)
  
  # Negative binomial size parameter
  # SEEMS LIKE THIS size IN INLA IS TREATED IN LOG SCALE, HERE IT NEED TO BE ADJUSTED
  nb_size <- exp(size_for_0nbinomial_observations)
  
  # Generate one replicated integer count for each observation unit
  simulate_zinb_variant0(
    mu = mu,
    size = nb_size,
    zero_probability = zero_probability
  )
}

replicate_formula_M2 <- ~ {
  eta_count <- (
    Intercept +
      beta_pop_den +
      beta_road_den +
      beta_n2k +
      beta_pop_road_inter +
      beta_super_reporters_binary +
      area_off +
      spatial +
      time
  ) # eta here is the linear terms
  
  # mean of negative binomial component
  mu <- exp(eta_count)
  
  # linear predictor of the extra zero component
  eta_zero <- (
    beta0_for_0nbinomial_observations +
      beta1_for_0nbinomial_observations + pop_den_in
  )
  
  # probability of entering the extra zero component
  zero_probability <- stats::plogis(eta_zero)
  
  # Negative binomial size parameter
  nb_size <- exp(size_for_0nbinomial_observations)
  
  # Generate one replicated integer count for each observation unit
  simulate_zinb_variant0(
    mu = mu,
    size = nb_size,
    zero_probability = zero_probability
  )
}


model_specs <- list(
  M1 = list(
    fit = fit_M1,
    replicate_formula = replicate_formula_M1
    
  ),
  M2 = list(
    fit = fit_M2,
    replicate_formula = replicate_formula_M2
  )
  
)

# 7) Generate or read posterior predictive results, including ECDF grid and yrep data ------------------

ppc_results <- read_or_build(
  path = file.path(
    output_dir,
    paste0(
      "posterior_predictive_results_",
      N_DRAWS,
      "_draws.rds"
    )
  ),
  builder = function() {
    generate_ppc_ecdf_all_models(
      model_specs = model_specs,
      newdata = model_df2,
      response_col = "n_events",
      n_draws = N_DRAWS,
      seed = PPC_SEED,
      x_cutoff = ECDF_CUTOFF
    )
  }
)

ecdf_grid <- ppc_results$ecdf_grid
yrep_by_model <- ppc_results$posterior_predictive
# now it should be able to be found through ways like yrep_by_model$M1

# 8) Plot ---------------------------------------------------------------

p_ecdf <- plot_ppc_ecdf(
  ecdf_grid = ecdf_grid,
  x_cutoff = ECDF_CUTOFF,
  title_text = "Posterior predictive ECDF comparison",
  zoom_zero = TRUE
)


# 9) Save --------------------------------------------------------

ggplot2::ggsave(
  filename = file.path(
    figure_dir,
    paste0(
      "posterior_predictive_ecdf_cutoff_",
      ECDF_CUTOFF,
      ".png"
    )
  ),
  plot = p_ecdf,
  width = 10,
  height = 6,
  dpi = 300
)

# replicates for each model
purrr::iwalk(
  yrep_by_model,
  function(yrep_data, model_name) {
    
    saveRDS(
      yrep_data,
      file = file.path(
        output_dir,
        paste0(
          "posterior_predictive_replicates_",
          model_name, "_",
          N_DRAWS,
          "_draws.rds"
        )
      ),
      compress = "xz"
    )
  }
)
