###################################
# 0406_residual_map_remake.R
# 
# Here it will load the existed residual and grid
# Not calculate anything nor sampling again
# No loading of INLA/inlabru
#
# Only save PNG for submission
#
####################################

suppressPackageStartupMessages({
  library(dplyr)
  library(sf)
  library(ggplot2)
})

# 1) Tag and loading ----------------------------------
TAG_COUNTRY <- "SWE"
TAG_RESOLUTION <- "5km"
TAG_TIME <- "2016-2025"
N_DRAWS <- 100L

result_dir <- file.path(
  "outputs/tables/residual_structure_related",
  TAG_COUNTRY, TAG_RESOLUTION, TAG_TIME
)
grid_path <- file.path(
  "data/processed/grid_and_counts",
  TAG_COUNTRY, TAG_RESOLUTION, TAG_TIME,
  "grid_with_spatial_id.rds"
)
summary_paths <- file.path(
  result_dir,
  paste0("Posterior_residual_summary_", c("M1", "M2"),
         "_", N_DRAWS, "draws.rds")
)
required_files <- c(grid_path, summary_paths)
missing_files <- required_files[!file.exists(required_files)]
if (length(missing_files) > 0L) {
  stop(
    "Missing saved inputs. Check the project working directory and tags:\n",
    paste(missing_files, collapse = "\n"),
    "\nThis script will not regenerate missing residual results."
  )
}

grid_used <- readRDS(grid_path)
residual_summary_M1 <- readRDS(summary_paths[1])
residual_summary_M2 <- readRDS(summary_paths[2])

# check
if (!inherits(grid_used, "sf")) stop("The grid must be an sf object.")
if (!all(c("grid_id", "geometry") %in% names(grid_used))) {
  stop("The grid must contain grid_id and geometry.")
}
if (anyNA(grid_used$grid_id) || anyDuplicated(grid_used$grid_id) > 0L) {
  stop("Grid IDs must be unique and non-missing.")
}

# 2) Attach grid by grid_id -------------------------------------

attach_grid <- function(summary_data) {

  tab <- sf::st_drop_geometry(summary_data)
  if (!all(c("grid_id", "year", "pearson_mean") %in% names(tab))) {
    stop("The summary must contain grid_id, year and pearson_mean.")
  }
  if ("geometry" %in% names(tab)) {
    stop("Unexpected geometry column in the summary table.")
  }
  if (anyNA(tab$grid_id) || !all(tab$grid_id %in% grid_used$grid_id)) {
    stop("Some summary grid IDs are missing from the saved grid.")
  }
  if (!is.numeric(tab$pearson_mean) ||
      !any(is.finite(tab$pearson_mean)) ||
      any(is.infinite(tab$pearson_mean))) {
    stop("Invalid pearson_mean values in the saved summary.")
  }
  mapped <- tab |>
    dplyr::left_join(
      grid_used |> dplyr::select(grid_id, geometry),
      by = "grid_id"
    ) |>
    sf::st_as_sf()
  stopifnot(nrow(mapped) == nrow(tab))
  for (column in names(tab)) {
    stopifnot(identical(mapped[[column]], tab[[column]]))
  }
  mapped
}

residual_summary_sf_M1 <- attach_grid(residual_summary_M1)
residual_summary_sf_M2 <- attach_grid(residual_summary_M2)

fig_dir <- file.path(
  "outputs/figures/map_and_event",
  TAG_COUNTRY, TAG_RESOLUTION, TAG_TIME,
  "residual_related", "submission"
)
dir.create(fig_dir, recursive = TRUE, showWarnings = FALSE)


# 2) Make plots -----------------------------------------
# still capped at 99% absolute values of residual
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
    title = NULL,
    subtitle = NULL,
    caption = NULL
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
    title = NULL,
    subtitle = NULL,
    caption = NULL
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
    paste0("M1_pearson_residual_mean_map_by_year_",N_DRAWS, "draws_submission.png")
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
    paste0("M2_pearson_residual_mean_map_by_year_",N_DRAWS, "draws_submission.png")
  ),
  plot = p_residual_map_M2,
  width = 16,
  height = 8,
  units = "in", dpi = 300,
  bg = "white"
)

