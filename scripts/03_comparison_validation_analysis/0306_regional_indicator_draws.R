############################################
# 0306_regional_indicator_draws.R
#
# based on unit-level indicator, which is from 0305
#
# This is based on R\utils_region.R, which is partially the legacy of an earlier
# related project and still developing.
# 
# Regional and national draw-wise indicators 
#
###########################################

suppressPackageStartupMessages({
  library(sf)
  library(dplyr)
  library(tidyr)
  library(ggplot2)
  library(geodata)
})

source("R/utils_region.R")

TAG_COUNTRY <- "SWE"
TAG_RESOLUTION <- "10km"
TAG_TIME <- "2016-2025"

N_DRAWS <- 100L
KEEP_THRESHOLD <- 0.999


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

grid_region_key <- assign_grid_to_region_drop_boundary(
  grid_sf = grid_used,
  regions_sf = regions3,
  grid_id_var = "grid_id",
  region_var = "region3",
  keep_threshold = KEEP_THRESHOLD
)

print(
  grid_region_key |>
    dplyr::count(
      keep_for_region_aggregation
    )
)

print(
  grid_region_key |>
    dplyr::filter(
      keep_for_region_aggregation
    ) |>
    dplyr::count(region3)
)

# 4) Draw-wise regional aggregation ------------------------------------
# Regional scale: delete boundary grids.
# National scale: Here keep boundary grids.
# A_valid_km2 as weighted variable for the arithmetic
# 

indicator_draws_M1 <- compute_indicator_draws_matrix(
  indicator_mat = indicator_M1,
  unit_df = model_df2,
  grid_region_key = grid_region_key,
  model_name = "M1",
  grid_id_var = "grid_id",
  year_var = "year",
  weight_var = "A_valid_km2",
  region_var = "region3",
  keep_var = "keep_for_region_aggregation",
  include_national = TRUE,
  national_include_boundary = TRUE
)

indicator_draws_M2 <- compute_indicator_draws_matrix(
  indicator_mat = indicator_M2,
  unit_df = model_df2,
  grid_region_key = grid_region_key,
  model_name = "M2",
  grid_id_var = "grid_id",
  year_var = "year",
  weight_var = "A_valid_km2",
  region_var = "region3",
  keep_var = "keep_for_region_aggregation",
  include_national = TRUE,
  national_include_boundary = TRUE
)

indicator_draws_both <- dplyr::bind_rows(
  indicator_draws_M1,
  indicator_draws_M2
)

# 5) Posterior summaries -----------------------------------------------

indicator_summary <- summarise_indicator_draws(
  indicator_draws_both
)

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
      "regional_national_indicator_draws_",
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
      "regional_national_indicator_summary_",
      N_DRAWS,
      ".rds"
    )
  )
)

# 6) Plotting -------------------------
p_M1 <- indicator_summary |>
  dplyr::filter(
    model == "M1"
  ) |>
  plot_indicator_uncertainty(
    style = "ribbon",
    interval = "ci95"
  ) +
  ggplot2::labs(
    title = "M1: Regional and national indicator"
  )

p_M2 <- indicator_summary |>
  dplyr::filter(
    model == "M2"
  ) |>
  plot_indicator_uncertainty(
    style = "ribbon",
    interval = "ci95"
  ) +
  ggplot2::labs(
    title = "M2: Regional and national indicator"
  )


ggplot2::ggsave(
  filename = file.path(
    figure_path,
    paste0("regional_national_indicator_M1_", N_DRAWS, "draws.png")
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
    paste0("regional_national_indicator_M2_", N_DRAWS, "draws.png")
  ),
  plot = p_M2,
  width = 9,
  height = 6,
  dpi = 300,
  bg = "white"
)