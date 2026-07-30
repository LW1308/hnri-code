##################################################
# E_check_0305_indicator_component.R
# 
# indicator_{s,t} = Intercept + u_s + v_t
#
# To identify whether unusual indicator maps are caused by:
# 1. spatial component mapping(I think so priorly.)
# 2. temporal component mapping (I don't think so.)
# 3. grid_id / graph index mismatch
# 4. geometry join problems
# 5. unexpected repetition of spatial values.
#
# This is an independent script to the final indicator plotting.
#
#################################################

# 0) Packages -----------------------------------------------------------

suppressPackageStartupMessages({
  library(inlabru)
  library(INLA)
  library(dplyr)
  library(tibble)
  library(sf)
  library(ggplot2)
  library(scales)
})


# 1) Tags and parameters ------------------------------------------------

TAG_COUNTRY <- "SWE"
TAG_RESOLUTION <- "5km"
TAG_TIME <- "2016-2025"

N_TEST_DRAWS <- 2L
SEED <- 20260729L


# 2) Paths --------------------------------------------------------------

grid_path <- file.path(
  "data/processed/grid_and_counts",
  TAG_COUNTRY,
  TAG_RESOLUTION,
  TAG_TIME
)

model_path <- file.path(
  "outputs/models",
  TAG_COUNTRY,
  TAG_RESOLUTION,
  TAG_TIME
)

output_dir <- file.path(
  "outputs/tables/unit_indicator_diagnostics",
  TAG_COUNTRY,
  TAG_RESOLUTION,
  TAG_TIME
)

fig_dir <- file.path(
  "outputs/figures/map_and_event",
  TAG_COUNTRY,
  TAG_RESOLUTION,
  TAG_TIME,
  "unit_indicator_diagnostics"
)

dir.create(
  output_dir,
  recursive = TRUE,
  showWarnings = FALSE
)

dir.create(
  fig_dir,
  recursive = TRUE,
  showWarnings = FALSE
)

# 3) Read and reconstruct evaluation data -------------------------------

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
    log_A =
      as.numeric(
        log1p(A_valid_km2)
      ),
    
    pop_den_in =
      as.numeric(
        scale(
          log1p(pop_density)
        )
      ),
    
    road_den_in =
      as.numeric(
        scale(
          log1p(road_density)
        )
      ),
    
    n2k_gauss_in =
      as.numeric(
        scale(n2k_gauss_log)
      ),
    
    super_reporters_binary =
      dplyr::if_else(
        super_reporters == 0,
        0,
        1
      ),
    
    unit_id =
      dplyr::row_number()
  )

# 4) Read fitted models -------------------------------------------------

fit_M1 <- readRDS(
  file.path(
    model_path,
    "fit_M1_ZINB_S3T2.rds"
  )
)

fit_M2 <- readRDS(
  file.path(
    model_path,
    "fit_M2_ZINB_S3T2_binary.rds"
  )
)


# 5) Read grid geometry -------------------------------------------------

grid_used <- readRDS(
  file.path(
    grid_path,
    paste0(
      "grid_valid_no_lakes_",
      TAG_COUNTRY, "_",
      TAG_RESOLUTION,
      "_EPSG3006.rds"
    )
  )
)

grid_geometry <- grid_used |>
  dplyr::select(
    grid_id,
    geometry
  ) |>
  dplyr::distinct(
    grid_id,
    .keep_all = TRUE
  )

if (anyDuplicated(grid_geometry$grid_id)) {
  stop(
    "grid_geometry contains duplicated grid_id values."
  )
}

# 6) Basic evaluation-data checks ------------------------------------

cat(
  "\n====================================================\n",
  "Basic evaluation-data(model_df2) checks\n",
  "====================================================\n",
  sep = ""
)

cat(
  "Number of rows: ",
  nrow(model_df2),
  "\n"
)

cat(
  "Unique grid_id values: ",
  dplyr::n_distinct(model_df2$grid_id),
  "\n"
)

cat(
  "Unique years: ",
  dplyr::n_distinct(model_df2$year),
  "\n"
)

cat(
  "Unique grid-year combinations: ",
  model_df2 |>
    sf::st_drop_geometry() |>
    dplyr::distinct(
      grid_id,
      year
    ) |>
    nrow(),
  "\n"
)


duplicate_grid_year <- model_df2 |>
  sf::st_drop_geometry() |>
  dplyr::count(
    grid_id,
    year,
    name = "n_rows"
  ) |>
  dplyr::filter(
    n_rows != 1L
  )

if (nrow(duplicate_grid_year) > 0L) {
  stop(
    "Some grid-year combinations do not have exactly one row."
  )
}


# 7) Generate separated indicator components -------------------------

component_formula <- ~ data.frame(
  intercept_component =
    Intercept,
  
  spatial_component =
    spatial,
  
  time_component =
    time,
  
  indicator_component =
    Intercept +
    spatial +
    time
)

# test 2
component_draws_M1 <- inlabru::generate(
  fit_M1,
  newdata = model_df2,
  formula = component_formula,
  n.samples = N_TEST_DRAWS,
  seed = SEED
)


component_draws_M2 <- inlabru::generate(
  fit_M2,
  newdata = model_df2,
  formula = component_formula,
  n.samples = N_TEST_DRAWS,
  seed = SEED
)

# 8) Check generated structure -----------------------------------------

cat(
  "\n====================================================\n",
  "Generated-object structure: M1\n",
  "====================================================\n",
  sep = ""
)

str(
  component_draws_M1,
  max.level = 2
)

cat(
  "\n====================================================\n",
  "Generated-object structure: M2\n",
  "====================================================\n",
  sep = ""
)

str(
  component_draws_M2,
  max.level = 2
)


if (!is.list(component_draws_M1)) {
  stop(
    "component_draws_M1 should be a list of data.frames."
  )
}

if (!is.list(component_draws_M2)) {
  stop(
    "component_draws_M2 should be a list of data.frames."
  )
}

if (length(component_draws_M1) != N_TEST_DRAWS) {
  stop(
    "Unexpected number of M1 test draws."
  )
}

if (length(component_draws_M2) != N_TEST_DRAWS) {
  stop(
    "Unexpected number of M2 test draws."
  )
}


required_component_columns <- c(
  "intercept_component",
  "spatial_component",
  "time_component",
  "indicator_component"
)


check_component_draw <- function(
    draw_df,
    evaluation_data,
    model_name,
    draw_id
) {
  
  missing_columns <- setdiff(
    required_component_columns,
    names(draw_df)
  )
  
  if (length(missing_columns) > 0L) {
    stop(
      model_name,
      ", draw ",
      draw_id,
      " is missing: ",
      paste(
        missing_columns,
        collapse = ", "
      )
    )
  }
  
  if (nrow(draw_df) != nrow(evaluation_data)) {
    stop(
      model_name,
      ", draw ",
      draw_id,
      " has ",
      nrow(draw_df),
      " rows, but evaluation_data has ",
      nrow(evaluation_data),
      " rows."
    )
  }
  
  expected_indicator <-
    draw_df$intercept_component +
    draw_df$spatial_component +
    draw_df$time_component
  
  if (!isTRUE(
    all.equal(
      expected_indicator,
      draw_df$indicator_component,
      tolerance = 1e-10
    )
  )) {
    stop(
      model_name,
      ", draw ",
      draw_id,
      ": indicator is not equal to ",
      "intercept + spatial + time."
    )
  }
  
  invisible(TRUE)
}


for (draw_id in seq_along(component_draws_M1)) {
  check_component_draw(
    draw_df =
      component_draws_M1[[draw_id]],
    
    evaluation_data =
      model_df2,
    
    model_name =
      "M1",
    
    draw_id =
      draw_id
  )
}


for (draw_id in seq_along(component_draws_M2)) {
  check_component_draw(
    draw_df =
      component_draws_M2[[draw_id]],
    
    evaluation_data =
      model_df2,
    
    model_name =
      "M2",
    
    draw_id =
      draw_id
  )
}


# 9) Attach unit information to one test draw ---------------------------

prepare_component_draw <- function(
    draw_df,
    evaluation_data,
    model_name,
    draw_id
) {
  
  tibble::as_tibble(draw_df) |>
    dplyr::mutate(
      model =
        model_name,
      
      draw_id =
        draw_id,
      
      unit_id =
        evaluation_data$unit_id,
      
      grid_id =
        evaluation_data$grid_id,
      
      year =
        evaluation_data$year,
      
      .before = 1
    )
}


component_M1_draw1 <- prepare_component_draw(
  draw_df =
    component_draws_M1[[1]],
  
  evaluation_data =
    model_df2,
  
  model_name =
    "M1",
  
  draw_id =
    1L
)


component_M2_draw1 <- prepare_component_draw(
  draw_df =
    component_draws_M2[[1]],
  
  evaluation_data =
    model_df2,
  
  model_name =
    "M2",
  
  draw_id =
    1L
)

# 10) Check whether spatial effect repeats across years -----------------

check_spatial_consistency <- function(
    component_df,
    model_name
) {
  
  consistency <- component_df |>
    dplyr::group_by(
      grid_id
    ) |>
    dplyr::summarise(
      n_rows =
        dplyr::n(),
      
      n_unique_spatial =
        dplyr::n_distinct(
          spatial_component
        ),
      
      spatial_min =
        min(
          spatial_component,
          na.rm = TRUE
        ),
      
      spatial_max =
        max(
          spatial_component,
          na.rm = TRUE
        ),
      
      .groups = "drop"
    )
  
  cat(
    "\n====================================================\n",
    model_name,
    ": spatial consistency across years\n",
    "====================================================\n",
    sep = ""
  )
  
  print(
    table(
      consistency$n_unique_spatial
    )
  )
  
  problematic <- consistency |>
    dplyr::filter(
      n_unique_spatial != 1L
    )
  
  cat(
    "Number of grids with more than one spatial value: ",
    nrow(problematic),
    "\n"
  )
  
  if (nrow(problematic) > 0L) {
    print(
      utils::head(
        problematic,
        20
      )
    )
  }
  
  consistency
}


spatial_consistency_M1 <- check_spatial_consistency(
  component_df =
    component_M1_draw1,
  
  model_name =
    "M1"
)


spatial_consistency_M2 <- check_spatial_consistency(
  component_df =
    component_M2_draw1,
  
  model_name =
    "M2"
)


saveRDS(
  spatial_consistency_M1,
  file.path(
    output_dir,
    "spatial_consistency_M1_draw1.rds"
  )
)

saveRDS(
  spatial_consistency_M2,
  file.path(
    output_dir,
    "spatial_consistency_M2_draw1.rds"
  )
)

# 11) Check spatial variation within each year --------------------------

summarise_spatial_by_year <- function(
    component_df,
    model_name
) {
  
  result <- component_df |>
    dplyr::group_by(
      year
    ) |>
    dplyr::summarise(
      n_units =
        dplyr::n(),
      
      n_unique_spatial =
        dplyr::n_distinct(
          spatial_component
        ),
      
      spatial_min =
        min(
          spatial_component,
          na.rm = TRUE
        ),
      
      spatial_q01 =
        stats::quantile(
          spatial_component,
          probs = 0.01,
          na.rm = TRUE,
          names = FALSE
        ),
      
      spatial_median =
        stats::median(
          spatial_component,
          na.rm = TRUE
        ),
      
      spatial_q99 =
        stats::quantile(
          spatial_component,
          probs = 0.99,
          na.rm = TRUE,
          names = FALSE
        ),
      
      spatial_max =
        max(
          spatial_component,
          na.rm = TRUE
        ),
      
      spatial_sd =
        stats::sd(
          spatial_component,
          na.rm = TRUE
        ),
      
      .groups = "drop"
    )
  
  cat(
    "\n====================================================\n",
    model_name,
    ": spatial variation by year\n",
    "====================================================\n",
    sep = ""
  )
  
  print(result)
  
  result
}


spatial_by_year_M1 <- summarise_spatial_by_year(
  component_df =
    component_M1_draw1,
  
  model_name =
    "M1"
)


spatial_by_year_M2 <- summarise_spatial_by_year(
  component_df =
    component_M2_draw1,
  
  model_name =
    "M2"
)


saveRDS(
  spatial_by_year_M1,
  file.path(
    output_dir,
    "spatial_by_year_M1_draw1.rds"
  )
)

saveRDS(
  spatial_by_year_M2,
  file.path(
    output_dir,
    "spatial_by_year_M2_draw1.rds"
  )
)

# 12) Find the most frequently repeated spatial values ------------------

find_common_spatial_values <- function(
    component_df,
    model_name,
    n_show = 20L
) {
  
  result <- component_df |>
    dplyr::distinct(
      grid_id,
      spatial_component
    ) |>
    dplyr::count(
      spatial_component,
      sort = TRUE,
      name = "n_grids"
    ) |>
    dplyr::slice_head(
      n = n_show
    )
  
  cat(
    "\n====================================================\n",
    model_name,
    ": most common spatial-component values\n",
    "====================================================\n",
    sep = ""
  )
  
  print(result)
  
  result
}


common_spatial_M1 <- find_common_spatial_values(
  component_df =
    component_M1_draw1,
  
  model_name =
    "M1"
)


common_spatial_M2 <- find_common_spatial_values(
  component_df =
    component_M2_draw1,
  
  model_name =
    "M2"
)


saveRDS(
  common_spatial_M1,
  file.path(
    output_dir,
    "common_spatial_values_M1_draw1.rds"
  )
)

saveRDS(
  common_spatial_M2,
  file.path(
    output_dir,
    "common_spatial_values_M2_draw1.rds"
  )
)


# 13) Prepare one spatial value per grid --------------------------------

extract_spatial_grid <- function(
    component_df,
    model_name
) {
  
  result <- component_df |>
    dplyr::select(
      grid_id,
      spatial_component
    ) |>
    dplyr::distinct(
      grid_id,
      .keep_all = TRUE
    )
  
  if (nrow(result) !=
      dplyr::n_distinct(component_df$grid_id)) {
    stop(
      model_name,
      ": failed to obtain one spatial value per grid."
    )
  }
  
  result
}


spatial_grid_M1 <- extract_spatial_grid(
  component_df =
    component_M1_draw1,
  
  model_name =
    "M1"
)


spatial_grid_M2 <- extract_spatial_grid(
  component_df =
    component_M2_draw1,
  
  model_name =
    "M2"
)


# 14) Attach geometry ---------------------------------------------------

spatial_sf_M1 <- spatial_grid_M1 |>
  dplyr::left_join(
    grid_geometry,
    by = "grid_id"
  ) |>
  sf::st_as_sf()


spatial_sf_M2 <- spatial_grid_M2 |>
  dplyr::left_join(
    grid_geometry,
    by = "grid_id"
  ) |>
  sf::st_as_sf()


if (nrow(spatial_sf_M1) != nrow(spatial_grid_M1)) {
  stop(
    "M1 geometry join changed the number of rows."
  )
}

if (nrow(spatial_sf_M2) != nrow(spatial_grid_M2)) {
  stop(
    "M2 geometry join changed the number of rows."
  )
}


# 15) Shared colour scale for spatial diagnostic maps ------------------

all_spatial_values <- c(
  spatial_sf_M1$spatial_component,
  spatial_sf_M2$spatial_component
)

common_spatial_limits <- stats::quantile(
  all_spatial_values,
  probs = c(
    0.01,
    0.99
  ),
  na.rm = TRUE,
  names = FALSE
)

common_spatial_breaks <- scales::breaks_pretty(
  n = 6
)(
  common_spatial_limits
)


common_spatial_scale <- function() {
  
  ggplot2::scale_fill_viridis_c(
    option = "viridis",
    limits = common_spatial_limits,
    breaks = common_spatial_breaks,
    oob = scales::squish,
    name = "Spatial effect"
  )
}


# 16) Plot pure spatial component --------------------------------------

plot_spatial_diagnostic <- function(
    spatial_sf,
    model_label
) {
  
  ggplot2::ggplot(
    data = spatial_sf,
    mapping = ggplot2::aes(
      fill = spatial_component
    )
  ) +
    ggplot2::geom_sf(
      colour = NA
    ) +
    common_spatial_scale() +
    ggplot2::coord_sf(
      datum = NA,
      expand = FALSE
    ) +
    ggplot2::labs(
      title = paste0(
        model_label,
        ": Spatial component in one posterior draw"
      ),
      subtitle = paste0(
        "Diagnostic map; draw 1 of ",
        N_TEST_DRAWS
      ),
      caption = paste0(
        "M1 and M2 use the same colour scale. ",
        "Limits are pooled 1st and 99th percentiles."
      )
    ) +
    ggplot2::theme_void(
      base_size = 11
    ) +
    ggplot2::theme(
      plot.title =
        ggplot2::element_text(
          face = "bold",
          size = 14
        ),
      
      legend.position =
        "right"
    )
}


p_spatial_M1 <- plot_spatial_diagnostic(
  spatial_sf =
    spatial_sf_M1,
  
  model_label =
    "M1"
)


p_spatial_M2 <- plot_spatial_diagnostic(
  spatial_sf =
    spatial_sf_M2,
  
  model_label =
    "M2"
)


ggplot2::ggsave(
  filename = file.path(
    fig_dir,
    "M1_spatial_component_diagnostic_draw1.png"
  ),
  plot = p_spatial_M1,
  width = 8,
  height = 10,
  units = "in",
  dpi = 300,
  bg = "white"
)


ggplot2::ggsave(
  filename = file.path(
    fig_dir,
    "M2_spatial_component_diagnostic_draw1.png"
  ),
  plot = p_spatial_M2,
  width = 8,
  height = 10,
  units = "in",
  dpi = 300,
  bg = "white"
)


# 17) Check spatial effect against northing coordinate -----------------

grid_centroids <- sf::st_centroid(
  grid_geometry
)

centroid_coordinates <- sf::st_coordinates(
  grid_centroids
)

grid_northing <- grid_centroids |>
  sf::st_drop_geometry() |>
  dplyr::mutate(
    centroid_x =
      centroid_coordinates[, 1],
    
    centroid_y =
      centroid_coordinates[, 2]
  ) |>
  dplyr::select(
    grid_id,
    centroid_x,
    centroid_y
  )


spatial_northing_M1 <- spatial_grid_M1 |>
  dplyr::left_join(
    grid_northing,
    by = "grid_id"
  )


spatial_northing_M2 <- spatial_grid_M2 |>
  dplyr::left_join(
    grid_northing,
    by = "grid_id"
  )


p_northing_M1 <- ggplot2::ggplot(
  spatial_northing_M1,
  ggplot2::aes(
    x = centroid_y,
    y = spatial_component
  )
) +
  ggplot2::geom_point(
    alpha = 0.15,
    size = 0.5
  ) +
  ggplot2::labs(
    title = "M1: Spatial effect against northing coordinate",
    x = "Northing coordinate",
    y = "Spatial effect"
  ) +
  ggplot2::theme_minimal()


p_northing_M2 <- ggplot2::ggplot(
  spatial_northing_M2,
  ggplot2::aes(
    x = centroid_y,
    y = spatial_component
  )
) +
  ggplot2::geom_point(
    alpha = 0.15,
    size = 0.5
  ) +
  ggplot2::labs(
    title = "M2: Spatial effect against northing coordinate",
    x = "Northing coordinate",
    y = "Spatial effect"
  ) +
  ggplot2::theme_minimal()


ggplot2::ggsave(
  filename = file.path(
    fig_dir,
    "M1_spatial_effect_vs_northing_draw1.png"
  ),
  plot = p_northing_M1,
  width = 9,
  height = 6,
  units = "in",
  dpi = 300,
  bg = "white"
)


ggplot2::ggsave(
  filename = file.path(
    fig_dir,
    "M2_spatial_effect_vs_northing_draw1.png"
  ),
  plot = p_northing_M2,
  width = 9,
  height = 6,
  units = "in",
  dpi = 300,
  bg = "white"
)


# 18) Time-component checks ---------------------------------------------

summarise_time_component <- function(
    component_df,
    model_name
) {
  
  result <- component_df |>
    dplyr::group_by(
      year
    ) |>
    dplyr::summarise(
      n_unique_time =
        dplyr::n_distinct(
          time_component
        ),
      
      time_value =
        dplyr::first(
          time_component
        ),
      
      .groups = "drop"
    )
  
  cat(
    "\n====================================================\n",
    model_name,
    ": time-component check\n",
    "====================================================\n",
    sep = ""
  )
  
  print(result)
  
  if (any(result$n_unique_time != 1L)) {
    warning(
      model_name,
      ": at least one year has more than one time-component value."
    )
  }
  
  result
}


time_summary_M1 <- summarise_time_component(
  component_df =
    component_M1_draw1,
  
  model_name =
    "M1"
)


time_summary_M2 <- summarise_time_component(
  component_df =
    component_M2_draw1,
  
  model_name =
    "M2"
)


time_summary_both <- dplyr::bind_rows(
  time_summary_M1 |>
    dplyr::mutate(
      model = "M1"
    ),
  
  time_summary_M2 |>
    dplyr::mutate(
      model = "M2"
    )
)


p_time <- ggplot2::ggplot(
  time_summary_both,
  ggplot2::aes(
    x = year,
    y = time_value,
    group = model,
    linetype = model
  )
) +
  ggplot2::geom_line(
    linewidth = 0.8
  ) +
  ggplot2::geom_point(
    size = 2
  ) +
  ggplot2::labs(
    title = "Temporal component in one posterior draw",
    x = "Year",
    y = "Temporal effect",
    linetype = "Model"
  ) +
  ggplot2::theme_minimal()


ggplot2::ggsave(
  filename = file.path(
    fig_dir,
    "M1_M2_time_component_diagnostic_draw1.png"
  ),
  plot = p_time,
  width = 9,
  height = 6,
  units = "in",
  dpi = 300,
  bg = "white"
)


# 19) Save component-level diagnostic tables ----------------------------

saveRDS(
  component_M1_draw1,
  file.path(
    output_dir,
    "component_values_M1_draw1.rds"
  ),
  compress = "xz"
)


saveRDS(
  component_M2_draw1,
  file.path(
    output_dir,
    "component_values_M2_draw1.rds"
  ),
  compress = "xz"
)


saveRDS(
  spatial_grid_M1,
  file.path(
    output_dir,
    "spatial_grid_M1_draw1.rds"
  ),
  compress = "xz"
)


saveRDS(
  spatial_grid_M2,
  file.path(
    output_dir,
    "spatial_grid_M2_draw1.rds"
  ),
  compress = "xz"
)

# EXTRA adj graph--------------------------------------------------
adj_mat <- readRDS(
  file.path("data/processed/adjacency", TAG_COUNTRY, TAG_RESOLUTION, TAG_TIME, "adjacency_mat.rds")
)

cat(
  "\n====================================================\n",
  "Spatial graph/index compatibility check\n",
  "====================================================\n",
  sep = ""
)

n_graph <- nrow(adj_mat)

grid_ids <- model_df2 |>
  sf::st_drop_geometry() |>
  dplyr::distinct(grid_id) |>
  dplyr::arrange(grid_id)

cat("Number of graph nodes:", n_graph, "\n")
cat("Number of unique grid_id values:", nrow(grid_ids), "\n")
cat("Minimum grid_id:", min(grid_ids$grid_id), "\n")
cat("Maximum grid_id:", max(grid_ids$grid_id), "\n")


cat(
  "Are grid IDs exactly 1:n_graph? ",
  identical(
    as.integer(grid_ids$grid_id),
    seq_len(n_graph)
  ),
  "\n"
)

grid_index_check <- grid_ids |>
  dplyr::mutate(
    expected_spatial_id = dplyr::row_number(),
    
    inside_graph_index_range =
      grid_id >= 1 &
      grid_id <= n_graph,
    
    equals_contiguous_index =
      grid_id == expected_spatial_id
  )

print(
  grid_index_check |>
    dplyr::summarise(
      n_grid_ids = dplyr::n(),
      
      n_inside_graph_range =
        sum(inside_graph_index_range),
      
      n_outside_graph_range =
        sum(!inside_graph_index_range),
      
      n_equal_contiguous_index =
        sum(equals_contiguous_index),
      
      n_not_equal_contiguous_index =
        sum(!equals_contiguous_index)
    )
)

# 20) Final message -----------------------------------------------------

message(
  paste0(
    "---------- End of E_0305 ",
    "Indicator-component diagnosis generated. ----------"
  )
)

