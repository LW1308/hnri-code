################################################
# utils_local_indicator_region_overlay.R
# Functions for a single-year local-indicator map with regional outlines.
# Called by 0408_local_indicator_one_year_regions.R.
# Uses existing posterior summaries; no model fitting or posterior sampling.
#################################################

check_overlay_summary <- function(summary_df, grid_sf, model_label) {
  if (!inherits(grid_sf, "sf") || !"grid_id" %in% names(grid_sf)) {
    stop("The grid must be an sf object containing grid_id.")
  }
  if (is.na(sf::st_crs(grid_sf))) {
    stop("The saved grid has no coordinate reference system.")
  }
  if (anyNA(grid_sf$grid_id) || anyDuplicated(grid_sf$grid_id)) {
    stop("Grid IDs must be unique and non-missing.")
  }
  if (!is.data.frame(summary_df) || inherits(summary_df, "sf") ||
      "geometry" %in% names(summary_df)) {
    stop(model_label, ": expected the original non-spatial summary table.")
  }
  required <- c("grid_id", "year", "indicator_mean")
  if (!all(required %in% names(summary_df))) {
    stop(model_label, ": missing grid_id, year or indicator_mean.")
  }
  if (nrow(summary_df) == 0L || !is.numeric(summary_df$indicator_mean) ||
      any(!is.finite(summary_df$indicator_mean))) {
    stop(model_label, ": indicator_mean must contain finite numeric values.")
  }
  if (anyNA(summary_df$grid_id) ||
      !all(summary_df$grid_id %in% grid_sf$grid_id)) {
    stop(model_label, ": some grid IDs are missing from the saved grid.")
  }
  if (anyNA(summary_df$year) ||
      anyDuplicated(summary_df[c("grid_id", "year")])) {
    stop(model_label, ": missing year or duplicate grid-year combinations.")
  }
  if ("model" %in% names(summary_df) &&
      (anyNA(summary_df$model) || any(summary_df$model != model_label))) {
    stop(model_label, ": model labels in the summary do not match its filename.")
  }
  invisible(TRUE)
}

make_one_year_indicator_sf <- function(summary_df, grid_sf,
                                       year_use, model_label) {
  check_overlay_summary(summary_df, grid_sf, model_label)
  if (length(year_use) != 1L || is.na(year_use)) {
    stop("Select exactly one non-missing year.")
  }
  selected <- summary_df[
    as.character(summary_df$year) == as.character(year_use),
    , drop = FALSE
  ]
  if (nrow(selected) == 0L) {
    stop(model_label, ": no saved indicator values for year ", year_use,
         ". Available years: ",
         paste(sort(unique(summary_df$year)), collapse = ", "))
  }

  # Match geometry by grid_id, never by the original row order.
  geometry_key <- sf::st_sf(
    grid_id = grid_sf$grid_id,
    geometry = sf::st_geometry(grid_sf)
  )
  result <- dplyr::left_join(selected, geometry_key, by = "grid_id") |>
    sf::st_as_sf()

  # Joining geometry must not alter any saved summary value or its row order.
  stopifnot(nrow(selected) == nrow(result))
  for (column in names(selected)) {
    stopifnot(identical(selected[[column]], result[[column]]))
  }
  result
}

plot_one_year_indicator_regions <- function(indicator_sf, regions_sf,
                                             fill_limits, fill_breaks,
                                             border_colour = "black",
                                             border_width = 0.35) {
  if (!inherits(regions_sf, "sf") || is.na(sf::st_crs(regions_sf))) {
    stop("The regional polygons must be an sf object with a known CRS.")
  }
  if (length(fill_limits) != 2L || any(!is.finite(fill_limits)) ||
      diff(fill_limits) <= 0) {
    stop("Colour limits must be two finite, increasing values.")
  }
  if (length(unique(indicator_sf$year)) != 1L) {
    stop("This plot function expects exactly one year.")
  }
  regions_use <- sf::st_transform(regions_sf, sf::st_crs(indicator_sf))

  ggplot2::ggplot() +
    ggplot2::geom_sf(
      data = indicator_sf,
      mapping = ggplot2::aes(fill = indicator_mean),
      colour = NA
    ) +
    # Transparent fill, visible boundaries; no indicator mapping on this layer.
    ggplot2::geom_sf(
      data = regions_use,
      fill = NA,
      colour = border_colour,
      linewidth = border_width,
      inherit.aes = FALSE,
      show.legend = FALSE
    ) +
    ggplot2::scale_fill_viridis_c(
      option = "viridis",
      direction = 1,
      limits = fill_limits,
      breaks = fill_breaks,
      oob = scales::squish,
      name = "Posterior mean\nindicator"
    ) +
    ggplot2::coord_sf(datum = NA, expand = FALSE) +
    ggplot2::labs(title = NULL, subtitle = NULL, caption = NULL) +
    ggplot2::theme_void(base_size = 11) +
    ggplot2::theme(
      legend.position = "right",
      legend.title = ggplot2::element_text(size = 9),
      legend.text = ggplot2::element_text(size = 8)
    )
}
