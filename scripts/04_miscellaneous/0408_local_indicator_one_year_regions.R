############################################################
# 0408_local_indicator_one_year_regions.R
# Single-year local indicator maps with regional outlines.
# Make them overlay
# Run this entire script from the existing project root.
#
# Put utils_local_indicator_region_overlay.R in the R/ folder.
# Reuses the existing R/utils_region_max_overlap.R definitions.
# Reads the same saved summaries as 0407; no INLA/inlabru needed.
# Existing scripts, indicator values and regional assignments are unchanged.
############################################################

suppressPackageStartupMessages({
  library(dplyr)
  library(sf)
  library(ggplot2)
  library(scales)
})

# 1) Settings ----------------------------------------------------------
TAG_COUNTRY <- "SWE"
TAG_RESOLUTION <- "20km"  # Set to "10km" or "20km" if needed.
TAG_TIME <- "2016-2025"
N_DRAWS <- 100L

YEAR_USE <- 2025L # say every year range at 2016-2025
MODELS_TO_PLOT <- c("M1", "M2")  # Each model gets its own single-year map.
#MODELS_TO_PLOT <- c("M2")
REGION_BORDER_COLOUR <- "black"
REGION_BORDER_WIDTH <- 0.35
FIG_WIDTH <- 6
FIG_HEIGHT <- 9
FIG_DPI <- 300
SAVE_PDF <- TRUE

# 2) Paths: same grid and indicator-summary filenames as 0407 -----------
plot_utils_file <- "R/utils_local_indicator_region_overlay.R"
region_utils_file <- "R/utils_region_max_overlap.R"

result_dir <- file.path(
  "outputs/tables/unit_indicator",
  TAG_COUNTRY, TAG_RESOLUTION, TAG_TIME
)
grid_file <- file.path(
  "data/processed/grid_and_counts",
  TAG_COUNTRY, TAG_RESOLUTION, TAG_TIME,
  "grid_with_spatial_id.rds"
)
summary_files <- stats::setNames(
  file.path(result_dir, paste0(
    "unit_indicator_summary_", c("M1", "M2"),
    "_", N_DRAWS, "draws.rds"
  )),
  c("M1", "M2")
)

# New cache for the actual regional polygons, not the grid assignment table.
# The region definitions are independent of grid resolution.
regions_cache_file <- file.path(
  "data/processed/regions", TAG_COUNTRY,
  "regions3_for_indicator_overlay.rds"
)
fig_dir <- file.path(
  "outputs/figures/map_and_event",
  TAG_COUNTRY, TAG_RESOLUTION, TAG_TIME,
  "unit_indicator", "submission", "single_year_regions"
)

# 3) Read and check saved local indicators ------------------------------
if (TAG_COUNTRY != "SWE") {
  stop("The existing make_swe_regions() function is specific to Sweden.")
}
if (length(MODELS_TO_PLOT) == 0L || anyNA(MODELS_TO_PLOT) ||
    !all(MODELS_TO_PLOT %in% c("M1", "M2")) ||
    anyDuplicated(MODELS_TO_PLOT)) {
  stop("MODELS_TO_PLOT must contain M1 and/or M2, without duplicates.")
}

# Always read both summaries to preserve the original joint colour limits,
# even when plotting just one model.
required_files <- c(plot_utils_file, grid_file, unname(summary_files))
missing_files <- required_files[!file.exists(required_files)]
if (length(missing_files)) {
  stop("Missing files. Check the project working directory and tags:\n",
       paste(missing_files, collapse = "\n"),
       "\nThis script does not regenerate indicator results.")
}
source(plot_utils_file, encoding = "UTF-8") # filling in functions
grid_used <- readRDS(grid_file)
summaries <- lapply(summary_files, readRDS)
for (model_label in names(summaries)) {
  check_overlay_summary(summaries[[model_label]], grid_used, model_label)
}
indicator_maps <- stats::setNames(lapply(MODELS_TO_PLOT, function(model_label) {
  make_one_year_indicator_sf(
    summaries[[model_label]], grid_used, YEAR_USE, model_label
  )
}), MODELS_TO_PLOT)

# 4) Reuse regional geometry or create it once ---------------------------
if (file.exists(regions_cache_file)) {
  regions3 <- readRDS(regions_cache_file)
  message("Using saved regional polygons: ", regions_cache_file)
} else {
  if (!file.exists(region_utils_file)) {
    stop("Missing existing function file: ", region_utils_file)
  }
  if (!requireNamespace("geodata", quietly = TRUE)) {
    stop("Package geodata is required to create the regional polygons once.")
  }
  source(region_utils_file, encoding = "UTF-8")
  message("Creating regional polygons using make_swe_regions(). ",
          "This first run may download GADM data.")
  regions3 <- make_swe_regions(crs_proj = 3006)
}

expected_regions <- c("Götaland", "Svealand", "Norrland")
if (!inherits(regions3, "sf") || !"region3" %in% names(regions3) ||
    is.na(sf::st_crs(regions3))) {
  stop("Regional polygons must contain region3 and a valid CRS.")
}
if (anyNA(regions3$region3) ||
    !setequal(as.character(regions3$region3), expected_regions) ||
    any(sf::st_is_empty(regions3))) {
  stop("Expected non-empty polygons for Götaland, Svealand and Norrland.")
}
regions3 <- sf::st_make_valid(regions3)
if (!file.exists(regions_cache_file)) {
  dir.create(dirname(regions_cache_file), recursive = TRUE, showWarnings = FALSE)
  saveRDS(regions3, regions_cache_file)
}

# 5) Preserve 0407's colour scale: BOTH models, ALL saved years -----------
# Select one year for plotting only; do not recalculate its indicator values.
common_indicator_limits <- stats::quantile(
  c(summaries$M1$indicator_mean, summaries$M2$indicator_mean),
  probs = c(0.01, 0.99), names = FALSE
)
common_indicator_breaks <- scales::breaks_pretty(n = 6)(common_indicator_limits)
message("Shared 1%-99% colour limits: ",
        paste(signif(common_indicator_limits, 6), collapse = " to "))

# 6) Plot and export ----------------------------------------------------
# No maximum-overlap assignment, clipping or regional averaging is needed.
# The outlines show the regional polygons; boundary cells keep their local
# indicator values and can visually straddle a regional boundary.
dir.create(fig_dir, recursive = TRUE, showWarnings = FALSE)
plots <- list()
for (model_label in MODELS_TO_PLOT) {
  p <- plot_one_year_indicator_regions(
    indicator_sf = indicator_maps[[model_label]],
    regions_sf = regions3,
    fill_limits = common_indicator_limits,
    fill_breaks = common_indicator_breaks,
    border_colour = REGION_BORDER_COLOUR,
    border_width = REGION_BORDER_WIDTH
  )
  plots[[model_label]] <- p
  file_stem <- paste0(
    model_label, "_grid_level_indicator_", YEAR_USE,
    "_regions_", N_DRAWS, "draws_", TAG_RESOLUTION
  )
  ggplot2::ggsave(
    filename = file.path(fig_dir, paste0(file_stem, ".png")),
    plot = p, width = FIG_WIDTH, height = FIG_HEIGHT,
    units = "in", dpi = FIG_DPI, bg = "white"
  )
  if (SAVE_PDF) {
    ggplot2::ggsave(
      filename = file.path(fig_dir, paste0(file_stem, ".pdf")),
      plot = p, width = FIG_WIDTH, height = FIG_HEIGHT,
      units = "in", bg = "white"
    )
  }
  message("Saved ", model_label, ": ", file.path(fig_dir, file_stem))
}

# RStudio preview: print(plots[["M2"]]) or print(plots[["M1"]]).
