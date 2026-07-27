# E_check_0304_automapping.R 
suppressPackageStartupMessages({
  library(inlabru)
  library(INLA)
  library(dplyr)
  library(purrr)
  library(tibble)
  library(sf)
})

source("R/utils_0nbinomial_pearson.R")
source("R/utils_io.R")
# 1) Tags and parameters  -----------------------------------------------

TAG_COUNTRY <- "SWE"
TAG_RESOLUTION <- "5km"
TAG_TIME <- "2016-2025"

N_DRAWS <- 100L
SEED <- 20260727L

# 2) Read data ---------------------------------------------
grid_path <- file.path("data/processed/grid_and_counts",
                       TAG_COUNTRY,
                       TAG_RESOLUTION,
                       TAG_TIME)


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



model_path <- file.path(
  "outputs/models/",
  TAG_COUNTRY,
  TAG_RESOLUTION,
  TAG_TIME
)


fit_M2 <- readRDS(
  file.path(
    model_path,
    "fit_M2_ZINB_S3T2_binary.rds"
  )
)
model_df2 <- model_df2 |>
  dplyr::mutate(
    unit_id = dplyr::row_number()
  )


test_generated <- inlabru::generate(
  fit_M2,
  newdata = model_df2[1:5, ],
  
  formula = ~ data.frame(
    Intercept_component = Intercept,
    pop_component = beta_pop_den,
    road_component = beta_road_den,
    n2k_component = beta_n2k,
    interaction_component = beta_pop_road_inter,
    super_component = beta_super_reporters_binary,
    spatial_component = spatial,
    time_component = time,
    
    eta_nb =
      Intercept +
      beta_pop_den +
      beta_road_den +
      beta_n2k +
      beta_pop_road_inter +
      beta_super_reporters_binary +
      spatial +
      time +
      log_A,
    
    beta0_zero =
      beta0_for_0nbinomial_observations,
    
    beta1_zero =
      beta1_for_0nbinomial_observations,
    
    eta_zero =
      beta0_for_0nbinomial_observations +
      beta1_for_0nbinomial_observations *
      pop_den_in,
    
    log_size_nb =
      size_for_0nbinomial_observations,
    
    size_nb =
      exp(size_for_0nbinomial_observations)
  ),
  
  n.samples = 2,
  seed = 1
)

str(test_generated)
test_generated[[1]]




















