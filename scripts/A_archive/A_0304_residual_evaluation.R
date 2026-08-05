############################################
# 0304_residual_evaluation.R
# 
# RESET with mapping (spatial_id)
#
# This does not rely on 0301 
# inlabru::generate() will be called again here
# 
# This is to realize the residual test suggested.
# Pearson residuals. Here specifically some points need clarifying.
#
# \hat{\mu}_{s,t} is here interpreted as the approximation
# of posterior mean value of counts at unit (s,t) under
# family = 0nbinomial. Technically the approximation here is calculated by averaging 
# samples of posterior mean value \mu_{s,t}, each of which is formed, 
# with respect to the corresponding theoretical formula of 0nbinomial, by
# one set of (hyper)parameter samples drawn from the joint posterior   
# distribution approximated from the selected fitted model.
#
# The same principle (making use of one set of (hyper)parameter samples to evaluate 
# the theoretical formula to obtain the targeted value's one sample, then averaging across these
# samples of target) is also applied to
# the denominator of the residual. Var(Y_{s,t}|\hat{\mu}_{s,t}) to be specific.
#
# Plots are generated and saved.
# Some valuable (interim) results are saved for possible future/reproducing the result. 
# family = "0nbinomial" variant = 0
#
###########################################

suppressPackageStartupMessages({
  library(inlabru)
  library(INLA)
  library(dplyr)
  library(purrr)
  library(tibble)
  library(sf)
  library(ggplot2)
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

model_path <- file.path(
  "outputs/models/",
  TAG_COUNTRY,
  TAG_RESOLUTION,
  TAG_TIME
)

fit_M1 <- readRDS(file.path(
  model_path,
  "fit_M1_ZINB_S3T4.rds"
))

fit_M2 <- readRDS(
  file.path(
    model_path,
    "fit_M2_ZINB_S3T4_binary.rds"
  )
)


output_dir <- file.path(
  "outputs/tables/residual_structure_related",
  TAG_COUNTRY, TAG_RESOLUTION, TAG_TIME
)

dir.create(
  output_dir,
  recursive = TRUE,
  showWarnings = FALSE
)

model_df2 <- model_df2 |>
  dplyr::mutate(
    unit_id = dplyr::row_number()
  )


# ------------------------------------------------------------
# Check the structure of model_df2 before generate()
# ------------------------------------------------------------

cat("\n----- Check model_df2 before generate() -----\n")

cat("Number of rows in model_df2: ",
    nrow(model_df2), "\n")

cat("Number of unique unit_id values: ",
    dplyr::n_distinct(model_df2$unit_id), "\n")

cat("Number of unique grid_id values: ",
    dplyr::n_distinct(model_df2$grid_id), "\n")

cat("Number of unique years: ",
    dplyr::n_distinct(model_df2$year), "\n")

cat("Number of unique grid-year combinations: ",
    model_df2 |>
      sf::st_drop_geometry() |>
      dplyr::distinct(grid_id, year) |>
      nrow(),
    "\n"
)

# Check whether one grid-year combination occurs more than once
duplicate_grid_year <- model_df2 |>
  dplyr::count(
    grid_id,
    year,
    name = "n_rows"
  ) |>
  dplyr::filter(
    n_rows > 1
  ) |>
  dplyr::arrange(
    dplyr::desc(n_rows)
  )

cat("Number of duplicated grid-year combinations: ",
    nrow(duplicate_grid_year), "\n")

if (nrow(duplicate_grid_year) > 0L) {
  print(utils::head(duplicate_grid_year, 20))
}













fig_dir <- file.path(
  "outputs/figures/map_and_event",
  TAG_COUNTRY, TAG_RESOLUTION, TAG_TIME, "residual_related"
)
dir.create(
  fig_dir,
  recursive = TRUE,
  showWarnings = FALSE
)


# 3) Generate joint posterior quantities --------------------------------
# The target here is to obtain the draw-wise components from the fitted model
# to calculate residuals further.
#   DETAILS: ---------------------------------------------
#   
#   eta_nb: 
#     complete (NB)formula predictor. The area offset is included.
#
#   eta_zero:
#     gamma_0 + gamma_1 * x_pop on the article or notes
#     beta0_for_0nbinomial_observations + beta1_for_0nbinomial_observations * pop_den_in
#
#   size_nb:
#     size_for_0nbinomial_observations 
#     generate() gives an INLA internal one
#     summary() shows a actual size (>0) 
#
#   These names come from E_inspect_0nbinomial_posterior_names.R
#
#   END DETAILS -----------------------------------------------
# 3 Contents------------------------------------------------------------------
#posterior_generated_M1 <- inlabru::generate(
#  fit_M1,
#  newdata = model_df2,
#  
#  #Fully making use of formula in inlabru::generate()
#  formula = ~ data.frame(
#    # components of inlabru's "formula" should be able to be handled automatically (mapping)
#    # within generate()
#    
#    eta_nb = 
#      Intercept +
#      beta_pop_den +
#      beta_road_den +
#      beta_n2k +
#      beta_pop_road_inter + 
#      spatial + 
#      time + 
#      log_A,
#  
#  
#    # these (hyper)parameters are not really components of the model formula
#    # they are something included in the likelihood (simple)
#    # inlabru should not be able to automatically map them
#    eta_zero = 
#      beta0_for_0nbinomial_observations +
##      beta1_for_0nbinomial_observations * 
#      pop_den_in,
#  
#    # from E_inspect
#    log_size_nb = size_for_0nbinomial_observations,
#    
#   size_nb = 
#      exp(size_for_0nbinomial_observations)
#    
#  ),
  #
#  n.samples = N_DRAWS,
#  seed = SEED
#
#)

#posterior_generated_M2 <- inlabru::generate(
#  fit_M2,
#  newdata = model_df2,
#  
#  #Fully making use of formula in inlabru::generate()
#  formula = ~ data.frame(
#    # components of inlabru's "formula" should be able to be handled automatically (mapping)
#    # within generate()
#    
#    eta_nb = 
#      Intercept +
#      beta_pop_den +
#      beta_road_den +
#      beta_n2k +
#      beta_pop_road_inter + 
#      beta_super_reporters_binary +
#      spatial + 
#      time + 
#      log_A,
#   
#    
#    # these (hyper)parameters are not really components of the model formula
#    # they are something included in the likelihood (simple)
#    # inlabru should not be able to automatically map them
#    eta_zero = 
#      beta0_for_0nbinomial_observations +
#      beta1_for_0nbinomial_observations * 
#      pop_den_in,
#    
#    # from E_inspect
#    log_size_nb = size_for_0nbinomial_observations,
#    
#    size_nb = 
#     exp(size_for_0nbinomial_observations)
#    
#  ),
#  
#  n.samples = N_DRAWS,
#  seed = SEED
#  
#)

posterior_generated_M1 <- read_or_build(
   file.path(output_dir, paste0("generate_joint_posterior_raw_M1_",N_DRAWS,"draws.rds")),
   builder = function(){
     inlabru::generate(
         fit_M1,
         newdata = model_df2,
         
         #Fully making use of formula in inlabru::generate()
         formula = ~ data.frame(
           # components of inlabru's "formula" should be able to be handled automatically (mapping)
           # within generate()
           
           eta_nb = 
             Intercept +
             beta_pop_den +
             beta_road_den +
             beta_n2k +
             beta_pop_road_inter + 
             spatial + 
             time + 
             log_A,
          
       
           # these (hyper)parameters are not really components of the model formula
           # they are something included in the likelihood (simple)
           # inlabru should not be able to automatically map them
           eta_zero = 
             beta0_for_0nbinomial_observations +
             beta1_for_0nbinomial_observations * 
             pop_den_in,
           
           # from E_inspect
           log_size_nb = size_for_0nbinomial_observations,
           
           size_nb = 
            exp(size_for_0nbinomial_observations)
           
         ),
         
         n.samples = N_DRAWS,
         seed = SEED
         
       )
   }
)


posterior_generated_M2 <- read_or_build(
  file.path(output_dir, paste0("generate_joint_posterior_raw_M2_",N_DRAWS,"draws.rds")),
  builder = function(){
    inlabru::generate(
      fit_M2,
      newdata = model_df2,
      
      #Fully making use of formula in inlabru::generate()
      formula = ~ data.frame(
        # components of inlabru's "formula" should be able to be handled automatically (mapping)
        # within generate()
        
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
        
        
        # these (hyper)parameters are not really components of the model formula
        # they are something included in the likelihood (simple)
        # inlabru should not be able to automatically map them
        eta_zero = 
          beta0_for_0nbinomial_observations +
          beta1_for_0nbinomial_observations * 
          pop_den_in,
        
        # from E_inspect
        log_size_nb = size_for_0nbinomial_observations,
        
        size_nb = 
          exp(size_for_0nbinomial_observations)
        
      ),
      
      n.samples = N_DRAWS,
      seed = SEED
      
    )
  }
)


# 4) Inspect generated structure ---------------------------------------
# Take M1 as example but 
# SAVE BOTH
# generate() should return one data.frame per joint posterior sample
# cat("check the structure of the generated posterior elements needed")
# str(posterior_generated_M1, max.level = 2)

if (!is.list(posterior_generated_M1)) {
  stop(
    "Expected generate() to return a list of sample-specific ",
    "data.frames. Inspect str(posterior_generated_M1)."
  )
}

if (length(posterior_generated_M1) != N_DRAWS) {
  stop(
    "Number of returned posterior samples differs from N_SAMPLES."
  )
}


# Save the unmodified generate() output first./Now it is replaced by read_or_build()
#saveRDS(
#  posterior_generated_M1,
#  file.path(
#    output_dir,
#    "generate_joint_posterior_raw_M1.rds"
#  ),
#  compress = "xz"
#)

#saveRDS(
#  posterior_generated_M2,
#  file.path(
#    output_dir,
#    "generate_joint_posterior_raw_M2.rds"
#  ),
#  compress = "xz"
#)

# 5) Convert one posterior draw into moments and residuals --------------------
# To process each sample drawn out of posterior distribution into moments and residuals of interest
process_one_sample <- function(
  sample_df,
  sample_id,
  evaluation_data
){
  required_columns <- c(
    "eta_nb",
    "eta_zero",
    "log_size_nb",
    "size_nb"
  )
  
  missing_columns <- setdiff(
    required_columns,
    names(sample_df)
  )
  if (nrow(sample_df) != nrow(evaluation_data)) {
    stop(
      "Generated sample has ",
      nrow(sample_df),
      " rows, whereas evaluation_data has ",
      nrow(evaluation_data),
      " rows."
    )
  }
  
  # Making use of functions in R/ with utils
  moments <- zinb_moments(
    eta_nb = sample_df$eta_nb,
    eta_zero = sample_df$eta_zero,
    size_nb = sample_df$size_nb
  )
  
  moments |>
    tibble::as_tibble() |>
    dplyr::mutate(
      sample_id = sample_id,
      unit_id = evaluation_data$unit_id,
      grid_id = evaluation_data$grid_id,
      year = evaluation_data$year,
      observed = evaluation_data$n_events,
      # here is of course draw-wise pearson residual
      # not really using add_pearson_residual() for some ids above
      pearson_residual = (.data$observed - .data$mean_y) /
        sqrt(.data$var_y),
    
      log_size_nb = sample_df$log_size_nb,
      
      .before = 1
      )
}

# 6) Posterior Pearson draw-wise residuals for all draws -----------------------
# map2_dfr(list1 list2 f(.x, .y, ...)); .x .y is i-th element in list1, list2 respectively in the i-th run 
posterior_residual_draws_M1 <- map2_dfr(
  posterior_generated_M1,
  seq_along(posterior_generated_M1),
  ~ process_one_sample(
    sample_df = .x,
    sample_id = .y,
    evaluation_data = model_df2
  )
)


posterior_residual_draws_M2 <- map2_dfr(
  posterior_generated_M2,
  seq_along(posterior_generated_M2),
  ~ process_one_sample(
    sample_df = .x,
    sample_id = .y,
    evaluation_data = model_df2
  )
)

# Saving
saveRDS(
  posterior_residual_draws_M1,
  file.path(
    output_dir,
    paste0("posterior_pearson_residual_M1_", N_DRAWS,"draws.rds")
  ),
  compress = "xz"
)


saveRDS(
  posterior_residual_draws_M2,
  file.path(
    output_dir,
    paste0("posterior_pearson_residual_M2_", N_DRAWS,"draws.rds")
  ),
  compress = "xz"
)

# 7) Summarizing ------------------------------

# The unit-level summary of the posterior draw-wise Pearson residuals
residual_summary_M1 <- summarise_pearson_draws(
  draws_long = posterior_residual_draws_M1,
  unit_id_col = "unit_id"
)

residual_summary_M2 <- summarise_pearson_draws(
  draws_long = posterior_residual_draws_M2,
  unit_id_col = "unit_id"
)

# save together with other information in each unit
unit_information <- model_df2 |>
  select(
    unit_id,
    grid_id,
    spatial_id, # RESET saves
    year,
    n_events,
    pop_den_in,
    road_den_in,
    n2k_gauss_in,
    int_pop_road,
    super_reporters_binary,
    log_A
  )

residual_summary_M1 <- unit_information |>
  left_join(
    residual_summary_M1,
    by = "unit_id"
  )

residual_summary_M2 <- unit_information |>
  left_join(
    residual_summary_M2,
    by = "unit_id"
  )

saveRDS(
  residual_summary_M1,
  file.path(
    output_dir,
    paste0("Posterior_residual_summary_M1_", N_DRAWS, "draws.rds")
  ),
  compress = "xz"
)


saveRDS(
  residual_summary_M2,
  file.path(
    output_dir,
    paste0("Posterior_residual_summary_M2_", N_DRAWS, "draws.rds")
  ),
  compress = "xz"
)


# 8) Residual (mean) map plotting -------------------------------
# Here so far these two maps have different color scale
# Check the residual distribution, see what the problem is, since some extreme values drive nearly the whole picture into white


residual_summary_sf_M1 <- residual_summary_M1 |>
  left_join(
    grid_used |>
      dplyr::select(grid_id, geometry),
    by = "grid_id"
  ) |>
  sf::st_as_sf()

residual_summary_sf_M2 <- residual_summary_M2 |>
  left_join(
    grid_used |>
      dplyr::select(grid_id, geometry),
    by = "grid_id"
  ) |>
  sf::st_as_sf()

# 8) 1 Check the extremity ------------------------

inspect_residual_distribution <- function(
    residual_df,
    model_name
) {
  x <- residual_df$pearson_mean
  
  cat(
    "\n====================================\n",
    model_name,
    "\n====================================\n"
  )
  
  print(
    summary(x)
  )
  
  print(
    stats::quantile(
      x,
      probs = c(
        0,
        0.001,
        0.005,
        0.01,
        0.025,
        0.05,
        0.25,
        0.50,
        0.75,
        0.95,
        0.975,
        0.99,
        0.995,
        0.999,
        1
      ),
      na.rm = TRUE
    )
  )
  
  cat(
    "\nNumber of negative values:",
    sum(x < 0, na.rm = TRUE)
  )
  
  cat(
    "\nNumber of positive values:",
    sum(x > 0, na.rm = TRUE)
  )
  
  cat(
    "\nNumber with |residual| > 2:",
    sum(abs(x) > 2, na.rm = TRUE)
  )
  
  cat(
    "\nNumber with |residual| > 3:",
    sum(abs(x) > 3, na.rm = TRUE),
    "\n"
  )
}

inspect_residual_distribution(
  residual_summary_M1,
  "M1"
)

inspect_residual_distribution(
  residual_summary_M2,
  "M2"
)

# Since the result hasn't shown yet, I will use 99% quantile of absolute mean residual as the limit to see the effect
residual_limit_M1 <- stats::quantile(
  abs(residual_summary_sf_M1$pearson_mean),
  probs = 0.99,
  na.rm = TRUE,
  names = FALSE
)

residual_limit_M2 <- stats::quantile(
  abs(residual_summary_sf_M2$pearson_mean),
  probs = 0.99,
  na.rm = TRUE,
  names = FALSE
)


# 8) 2 plot making ------------------------

p_residual_map_M1 <- ggplot(
  residual_summary_sf_M1,
  aes(fill = pearson_mean)
) + 
  geom_sf(
    colour = NA
  ) + 
  facet_wrap(
    vars(year),
    ncol = 5
  ) + 
  scale_fill_gradient2(
    low = "#2166AC",
    mid = "white",
    high = "#B2182B",
    midpoint = 0,
    limits = c(
      -residual_limit_M1,
      residual_limit_M1
    ),
    oob = scales::squish,
    name = "Mean Pearson\nresidual"
  ) +
  coord_sf(
    datum = NA
  ) + 
  labs(
    title = paste0("M1: Posterior mean of draw-wise Pearson residuals\n", "Based on ", N_DRAWS, " draws"),
    subtitle = paste0(
      "Colour scale truncated symmetrically at the ",
      "99th percentile of absolute residuals"
    ),
    caption = paste0(
      "Residual shown for each grid-year unit: ",
      "posterior mean across joint posterior draws"
    )
  ) + 
  theme_void() +
  theme(
    strip.text = element_text(
      size = 11,
      face = "bold"
    ),
    plot.title = element_text(
      size = 15,
      face = "bold"
    ),
    legend.position = "right",
    legend.title = element_text(
      size = 10
    ),
    legend.text = element_text(
      size = 9
    ),
    panel.spacing = grid::unit(
      0.6,
      "lines"
    )
  )



p_residual_map_M2<- ggplot(
  residual_summary_sf_M2,
  aes(fill = pearson_mean)
) + 
  geom_sf(
    colour = NA
  ) + 
  facet_wrap(
    vars(year),
    ncol = 5
  ) + 
  scale_fill_gradient2(
    low = "#2166AC",
    mid = "white",
    high = "#B2182B",
    midpoint = 0,
    limits = c(
      -residual_limit_M2,
      residual_limit_M2
    ),
    oob = scales::squish,
    name = "Mean Pearson\nresidual"
  ) +
  coord_sf(
    datum = NA
  ) + 
  labs(
    title = paste0("M2: Posterior mean of draw-wise Pearson residuals\n", "Based on ", N_DRAWS, " draws"),
    subtitle = paste0(
      "Colour scale truncated symmetrically at the ",
      "99th percentile of absolute residuals"
    ),
    caption = paste0(
      "Residual shown for each grid-year unit: ",
      "posterior mean across joint posterior draws"
    )
  ) + 
  theme_void() +
  theme(
    strip.text = element_text(
      size = 11,
      face = "bold"
    ),
    plot.title = element_text(
      size = 15,
      face = "bold"
    ),
    legend.position = "right",
    legend.title = element_text(
      size = 10
    ),
    legend.text = element_text(
      size = 9
    ),
    panel.spacing = grid::unit(
      0.6,
      "lines"
    )
  )


ggsave(
  filename = file.path(
    fig_dir,
    paste0("M1_pearson_residual_mean_map_by_year_",N_DRAWS, "draws.png")
  ),
  plot = p_residual_map_M1,
  width = 16,
  height = 8,
  units = "in", dpi = 300,
  bg = "white"
)



ggsave(
  filename = file.path(
    fig_dir,
    paste0("M2_pearson_residual_mean_map_by_year_",N_DRAWS, "draws.png")
  ),
  plot = p_residual_map_M2,
  width = 16,
  height = 8,
  units = "in", dpi = 300,
  bg = "white"
)


message("---------- The end of 0304, maps of Pearson residual means are generated. -----------")













