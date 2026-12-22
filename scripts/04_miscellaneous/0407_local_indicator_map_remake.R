#########################################
# 0407_local_indicator_map_remake.R
#
# summarize local indicators from existing file
# No sampling nor calculating again
# Do not import INLA/inlabru
#
# Saving a previous setting except captions/titles
#
############################################

suppressPackageStartupMessages({
  library(dplyr)
  library(sf)
  library(ggplot2)
  library(scales)
})

# 1) Tag and Load ------------------------------------

TAG_COUNTRY <- "SWE"
TAG_RESOLUTION <- "5km"
TAG_TIME <- "2016-2025"
N_DRAWS <- 100L

result_dir <- file.path(
  "outputs/tables/unit_indicator",
  TAG_COUNTRY, TAG_RESOLUTION, TAG_TIME
)
grid_file <- file.path(
  "data/processed/grid_and_counts",
  TAG_COUNTRY, TAG_RESOLUTION, TAG_TIME,
  "grid_with_spatial_id.rds"
)

summary_files <- file.path(
  result_dir,
  paste0("unit_indicator_summary_", c("M1", "M2"),
         "_", N_DRAWS, "draws.rds")
)
input_files <- c(grid_file, summary_files)
missing_files <- input_files[!file.exists(input_files)]
if (length(missing_files) > 0L) {
  stop(
    "Missing saved inputs. Check the project working directory and tags:\n",
    paste(missing_files, collapse = "\n"),
    "\nThis script will not regenerate missing indicator results."
  )
}


# 2) Simple checking ---------------------
grid_used <- readRDS(grid_file)
indicator_summary_M1 <- readRDS(summary_files[1])
indicator_summary_M2 <- readRDS(summary_files[2])

if (!inherits(grid_used, "sf") ||
    !all(c("grid_id", "geometry") %in% names(grid_used))) {
  stop("The grid must be an sf object with grid_id and geometry.")
}
if (anyNA(grid_used$grid_id) || anyDuplicated(grid_used$grid_id) > 0L) {
  stop("Grid IDs must be unique and non-missing.")
}

check_summary <- function(x, model_label) {
  if (!is.data.frame(x) || inherits(x, "sf") || "geometry" %in% names(x)) {
    stop(model_label, ": expected the original non-spatial summary table.")
  }
  if (!all(c("grid_id", "year", "indicator_mean") %in% names(x))) {
    stop(model_label, ": missing grid_id, year or indicator_mean.")
  }
  if (!is.numeric(x$indicator_mean) || nrow(x) == 0L ||
      any(!is.finite(x$indicator_mean))) {
    stop(model_label, ": invalid indicator_mean values.")
  }
  if (anyNA(x$grid_id) || !all(x$grid_id %in% grid_used$grid_id)) {
    stop(model_label, ": some grid IDs are missing from the saved grid.")
  }
  if (anyNA(x$year) || anyDuplicated(x[c("grid_id", "year")]) > 0L) {
    stop(model_label, ": missing year or duplicate grid-year combinations.")
  }
  invisible(TRUE)
}
check_summary(indicator_summary_M1, "M1")
check_summary(indicator_summary_M2, "M2")


# 3) Make figures prep --------------------------------------

fig_dir <- file.path(
  "outputs/figures/map_and_event",
  TAG_COUNTRY, TAG_RESOLUTION, TAG_TIME,
  "unit_indicator", "submission"
)
dir.create(fig_dir, recursive = TRUE, showWarnings = FALSE)

indicator_summary_sf_M1 <- indicator_summary_M1 |>
  left_join(
    grid_used |> select(grid_id, geometry),
    by = "grid_id"
  ) |>
  st_as_sf()


indicator_summary_sf_M2 <- indicator_summary_M2 |>
  left_join(
    grid_used |> select(grid_id, geometry),
    by = "grid_id"
  ) |>
  st_as_sf()

check_join <- function(before, after) {
  stopifnot(nrow(before) == nrow(after))
  for (column in names(before)) {
    stopifnot(identical(before[[column]], after[[column]]))
  }
  invisible(TRUE)
}
check_join(indicator_summary_M1, indicator_summary_sf_M1)
check_join(indicator_summary_M2, indicator_summary_sf_M2)

# 4) Plot the unit indicator ------------------------------------------------
# Just like 0304 residual plot, avoiding the extreme values lead the plot to purely
# not informative; 
# Now the joint 1-99% quantiles are used as the limit(range) of the color scale
common_indicator_limits <- stats::quantile(
  c(
    indicator_summary_sf_M1$indicator_mean,
    indicator_summary_sf_M2$indicator_mean
  ),
  probs = c(0.01, 0.99),
  names = FALSE
)
# create some beautiful breaks on common_indicator_limits
common_indicator_breaks <- scales::breaks_pretty(
  n = 6
)(common_indicator_limits)


# color scale definition
common_indicator_fill_scale <- function() {
  ggplot2::scale_fill_viridis_c(
    option = "viridis",
    direction = 1,
    limits = common_indicator_limits,
    breaks = common_indicator_breaks,
    oob = scales::squish,
    name = "Posterior mean\nindicator"
  )
}

# Plot function definition, using the same color limit setting

plot_indicator_map <- function(
    indicator_sf,
    model_label,
    n_draws
) {
  
  p <- ggplot2::ggplot(
    data = indicator_sf,
    mapping = ggplot2::aes(
      fill = indicator_mean
    )
  ) +
    ggplot2::geom_sf(
      colour = NA
    ) +
    ggplot2::facet_wrap(
      ggplot2::vars(year),
      ncol = 5
    ) +
    common_indicator_fill_scale() +
    ggplot2::coord_sf(
      datum = NA,
      expand = FALSE
    ) +
    ggplot2::labs(
      title = NULL,
      subtitle = NULL,
      caption = NULL
    ) +
    ggplot2::theme_void(
      base_size = 11
    ) +
    ggplot2::theme(
      strip.text = ggplot2::element_text(
        size = 10,
        face = "bold"
      ),
      plot.title = ggplot2::element_text(
        size = 15,
        face = "bold"
      ),
      plot.subtitle = ggplot2::element_text(
        size = 10,
        margin = ggplot2::margin(b = 8)
      ),
      plot.caption = ggplot2::element_text(
        size = 8,
        hjust = 0
      ),
      legend.position = "right",
      legend.title = ggplot2::element_text(
        size = 9
      ),
      legend.text = ggplot2::element_text(
        size = 8
      ),
      panel.spacing = grid::unit(
        0.4,
        "lines"
      )
    )
  
  p
}

#making plots
p_indicator_M1 <- plot_indicator_map(
  indicator_sf = indicator_summary_sf_M1,
  model_label = "M1",
  n_draws = N_DRAWS
)

p_indicator_M2 <- plot_indicator_map(
  indicator_sf = indicator_summary_sf_M2,
  model_label = "M2",
  n_draws = N_DRAWS
)

#saving

ggsave(
  filename = file.path(
    fig_dir,
    paste0("M1_grid_level_indicator_map_by_year_", N_DRAWS, "draws.png")),
  
  plot = p_indicator_M1,
  width = 16,
  height = 8,
  units = "in", dpi = 300,
  bg = "white"
)

ggsave(
  filename = file.path(
    fig_dir,
    paste0("M2_grid_level_indicator_map_by_year_", N_DRAWS, "draws.png")),
  
  plot = p_indicator_M2,
  width = 16,
  height = 8,
  units = "in", dpi = 300,
  bg = "white"
  
)

