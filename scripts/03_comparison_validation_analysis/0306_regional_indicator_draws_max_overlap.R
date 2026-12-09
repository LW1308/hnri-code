############################################
# 0306_regional_indicator_draws_max_overlap.R
#
# based on unit-level indicator, which is from 0305
#
# This is based on R\utils_region_max_overlap.R
# 
# Regional and national draw-wise indicators 
#
# Converted in order to remake plots for submission
# REPLOT_ONLY TRUE means we do not need to allocate regions again
#
###########################################

suppressPackageStartupMessages({
  library(sf)
  library(dplyr)
  library(tidyr)
  library(ggplot2)
  library(geodata)
})

source("R/utils_region_max_overlap.R")

TAG_COUNTRY <- "SWE"
TAG_RESOLUTION <- "20km"
TAG_TIME <- "2016-2025"

N_DRAWS <- 100L
KEEP_THRESHOLD <- 0.999

REPLOT_ONLY <- TRUE # remake part, if not generated then FALSE 

# 1) Paths -----------------------------------------

grid_path <- file.path(
  "data/processed/grid_and_counts",
  TAG_COUNTRY,
  TAG_RESOLUTION,
  TAG_TIME
)

indicator_path <- file.path(
  "outputs/tables/unit_indicator",
  TAG_COUNTRY,
  TAG_RESOLUTION,
  TAG_TIME
)

output_path <- file.path(
  "outputs/tables/regional_indicator",
  TAG_COUNTRY,
  TAG_RESOLUTION,
  TAG_TIME
)

figure_path <- file.path(
  "outputs/figures/regional_indicator",
  TAG_COUNTRY,
  TAG_RESOLUTION,
  TAG_TIME
)

dir.create(
  output_path,
  recursive = TRUE,
  showWarnings = FALSE
)

dir.create(
  figure_path,
  recursive = TRUE,
  showWarnings = FALSE
)

# 2) Read data ----------------------------------------------------------
# if it already exists we only want a new figure
# we dont need to run everything again
if (REPLOT_ONLY) {
  
  summary_file <- file.path(
    output_path,
    paste0(
      "Overlaping_regional_national_indicator_summary_",
      N_DRAWS,
      ".rds"
    )
  )
  
  if (!file.exists(summary_file)) {
    stop("Existing summary file not found", summary_file)
  }
  
  indicator_summary <- readRDS(summary_file)
  
} else {
  
grid_used <- readRDS(
  file.path(
    grid_path,
    "grid_with_spatial_id.rds"
  )
)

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
    log_A = as.numeric(log(A_valid_km2)),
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


indicator_M1 <- readRDS(
  file.path(
    indicator_path,
    paste0(
      "draw_wise_",
      N_DRAWS,
      "_draws_unit_indicator_M1.rds"
    )
  )
)

indicator_M2 <- readRDS(
  file.path(
    indicator_path,
    paste0(
      "draw_wise_",
      N_DRAWS,
      "_draws_unit_indicator_M2.rds"
    )
  )
)

# 3) Region definition and grid assignment ----------------------
regions3 <- make_swe_regions(
  crs_proj = 3006
)

grid_region_key <- assign_grid_to_region_max_overlap(
  grid_sf = grid_used,
  regions_sf = regions3,
  grid_id_var = "grid_id",
  region_var = "region3"
)

print(
  grid_region_key |>
    dplyr::count(is_boundary_grid)
)

print(
  grid_region_key |>
    dplyr::count(region3)
)

# 4) Draw-wise regional aggregation ------------------------------------
# Regional scale: assign every boundary grid completely to the region
# with the largest overlap (winner-takes-all).
# National scale: keep all valid grids.
# A_valid_km2 is still the weight used in the arithmetic mean
# 

indicator_draws_M1 <- compute_indicator_draws_matrix_max_overlap(
  indicator_mat = indicator_M1,
  unit_df = model_df2,
  grid_region_key = grid_region_key,
  model_name = "M1",
  grid_id_var = "grid_id",
  year_var = "year",
  weight_var = "A_valid_km2",
  region_var = "region3",
  include_national = TRUE
)

indicator_draws_M2 <- compute_indicator_draws_matrix_max_overlap(
  indicator_mat = indicator_M2,
  unit_df = model_df2,
  grid_region_key = grid_region_key,
  model_name = "M2",
  grid_id_var = "grid_id",
  year_var = "year",
  weight_var = "A_valid_km2",
  region_var = "region3",
  include_national = TRUE
)

indicator_draws_both <- dplyr::bind_rows(
  indicator_draws_M1,
  indicator_draws_M2
)


# 5) Posterior summaries -----------------------------------------------

indicator_summary <- summarise_indicator_draws(
  indicator_draws_both
)

# for dynamic continuous x breaks in the plot
year_breaks <- sort(unique(indicator_summary$year))

saveRDS(
  grid_region_key,
  file.path(
    output_path,
    "grid_region_key.rds"
  )
)

saveRDS(
  indicator_draws_both,
  file.path(
    output_path,
    paste0(
      "Overlaping_regional_national_indicator_draws_",
      N_DRAWS,
      ".rds"
    )
  )
)

saveRDS(
  indicator_summary,
  file.path(
    output_path,
    paste0(
      "Overlaping_regional_national_indicator_summary_",
      N_DRAWS,
      ".rds"
    )
  )
)


} # END REPLOT computing LOOP

# 6) Plotting -------------------------
year_breaks <- sort(unique(indicator_summary$year)) #no matter
# if we recalculate or load existing file, we use the corresponding table for years here

p_M1 <- indicator_summary |>
  dplyr::filter(
    model == "M1"
  ) |>
  plot_indicator_uncertainty(
    style = "ribbon",
    interval = "ci95"
  ) +
  scale_x_continuous(
    breaks = year_breaks,
    labels = year_breaks
  ) +
  
  ggplot2::labs(
    title = NULL,
    subtitle = NULL,
    caption = NULL
  )

p_M2 <- indicator_summary |>
  dplyr::filter(
    model == "M2"
  ) |>
  plot_indicator_uncertainty(
    style = "ribbon",
    interval = "ci95"
  ) +
  scale_x_continuous(
    breaks = year_breaks,
    labels = year_breaks
  ) +
  ggplot2::labs(
    title = NULL,
    subtitle = NULL,
    caption = NULL
  )


ggplot2::ggsave(
  filename = file.path(
    figure_path,
    paste0("Overlaping_regional_national_indicator_M1_", N_DRAWS, "draws_",TAG_RESOLUTION,"_submission.png")
  ),
  plot = p_M1,
  width = 9,
  height = 6,
  dpi = 300,
  bg = "white"
)

ggplot2::ggsave(
  filename = file.path(
    figure_path,
    paste0("Overlaping_regional_national_indicator_M2_", N_DRAWS, "draws_",TAG_RESOLUTION,"_submission.png")
  ),
  plot = p_M2,
  width = 9,
  height = 6,
  dpi = 300,
  bg = "white"
)

