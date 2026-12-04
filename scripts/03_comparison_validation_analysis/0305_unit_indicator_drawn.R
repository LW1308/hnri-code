#########################################################
# 0305_unit_indicator_drawn.R
#
# RESET mapping 
# INDEPENDENT TO OTHER 03xx results
#
# DRAW-WISE Indicator per unit
# So this is not value directly extracted from the fitted models' summaries (mean)
# This can calculate sets of draw-wise indicator 
# for each unit
# Then the map of mean values can be calculated based on samples.
# 100 samples -> Example
#
# Plot remake for submission is in a separate script 0407. 
#
############################################################
suppressPackageStartupMessages({
  library(inlabru)
  library(INLA)
  library(dplyr)
  library(purrr)
  library(tibble)
  library(sf)
  library(ggplot2)
  library(scales)
})

source("R/utils_io.R")
# 1) Tags and parameters  -----------------------------------------------

TAG_COUNTRY <- "SWE"
TAG_RESOLUTION <- "20km"
TAG_TIME <- "2016-2025"

N_DRAWS <- 100L
SEED <- 20260729L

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

model_path <- file.path(
  "outputs/models/",
  TAG_COUNTRY,
  TAG_RESOLUTION,
  TAG_TIME
)

fit_M1 <- readRDS(file.path(
  model_path,
  "fit_M1_NB_S3T4.rds"
))

fit_M2 <- readRDS(
  file.path(
    model_path,
    "fit_M2_NB_S3T4_binary.rds"
  )
)

output_dir <- file.path(
  "outputs/tables/unit_indicator",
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

fig_dir <- file.path(
  "outputs/figures/map_and_event",
  TAG_COUNTRY, TAG_RESOLUTION, TAG_TIME, "unit_indicator"
)
dir.create(
  fig_dir,
  recursive = TRUE,
  showWarnings = FALSE
)

# 3) Calculate draw-wise unit-level indicator ------------------------------

unit_indicator_formula <- ~ Intercept + spatial + time 

draw_wise_unit_indicator_M1 <- read_or_build(
  file.path(output_dir, paste0("draw_wise_", N_DRAWS, "_draws_unit_indicator_M1.rds")),
  builder = function(){
    inlabru::generate(
      fit_M1,
      newdata = model_df2,
      formula = unit_indicator_formula,
      n.samples = N_DRAWS,
      seed = SEED
    )

  }
)


draw_wise_unit_indicator_M2 <- read_or_build(
  file.path(output_dir, paste0("draw_wise_", N_DRAWS, "_draws_unit_indicator_M2.rds")),
  builder = function(){
    inlabru::generate(
      fit_M2,
      newdata = model_df2,
      formula = unit_indicator_formula,
      n.samples = N_DRAWS,
      seed = SEED
    )
    
  }
)

# take a look
#str(
##  draw_wise_unit_indicator_M1,
#  max.level = 2
#)

#length(draw_wise_unit_indicator_M1)

#str(draw_wise_unit_indicator_M1[[1]])
#length(draw_wise_unit_indicator_M1[[1]])
# generate() here gives a matrix out 
# matrix size: 187640 x 100 


#simple check
check_indicator_matrix <- function(
    indicator_matrix,
    evaluation_data,
    n_draws,
    model_name
) {
  
  if (!is.matrix(indicator_matrix)) {
    stop(
      model_name,
      ": generated indicator object is not a matrix."
    )
  }
  
  expected_dim <- c(
    nrow(evaluation_data),
    n_draws
  )
  
  if (!identical(
    dim(indicator_matrix),
    expected_dim
  )) {
    stop(
      model_name,
      ": expected dimensions ",
      paste(expected_dim, collapse = " x "),
      ", but obtained ",
      paste(dim(indicator_matrix), collapse = " x "),
      "."
    )
  }
  
  if (any(!is.finite(indicator_matrix))) {
    stop(
      model_name,
      ": indicator matrix contains non-finite values."
    )
  }
  
  invisible(TRUE)
} #expect dim(draw_wise_unit_indicator_MX) = 187640 100


check_indicator_matrix(
  indicator_matrix = draw_wise_unit_indicator_M1,
  evaluation_data = model_df2,
  n_draws = N_DRAWS,
  model_name = "M1"
)

check_indicator_matrix(
  indicator_matrix = draw_wise_unit_indicator_M2,
  evaluation_data = model_df2,
  n_draws = N_DRAWS,
  model_name = "M2"
)
# 4) Summarize unit level indicator ----------------------------------
summarise_indicator_matrix <- function(
    indicator_matrix,
    evaluation_data,
    model_name
) {
  
  
  tibble::tibble(
    model = model_name,
    
    unit_id = evaluation_data$unit_id,
    
    grid_id = evaluation_data$grid_id,
    
    year = evaluation_data$year,
    
  
    indicator_mean =
      rowMeans(indicator_matrix),
    
    # Posterior median
    indicator_median =
      apply(
        indicator_matrix,
        MARGIN = 1L,
        FUN = stats::median
      ),
    
    # Posterior standard deviation
    indicator_sd =
      apply(
        indicator_matrix,
        MARGIN = 1L,
        FUN = stats::sd
      ),
    
    # Lower bound of the 95% credible interval
    indicator_q025 =
      apply(
        indicator_matrix,
        MARGIN = 1L,
        FUN = stats::quantile,
        probs = 0.025,
        names = FALSE
      ),
    
    # Upper bound of the 95% credible interval
    indicator_q975 =
      apply(
        indicator_matrix,
        MARGIN = 1L,
        FUN = stats::quantile,
        probs = 0.975,
        names = FALSE
      ),
    
    # Posterior probability that the indicator is positive
    prob_indicator_positive =
      rowMeans(indicator_matrix > 0)
  )
}

indicator_summary_M1 <- summarise_indicator_matrix(
  indicator_matrix = draw_wise_unit_indicator_M1,
  evaluation_data = model_df2,
  model_name = "M1"
)

indicator_summary_M2 <- summarise_indicator_matrix(
  indicator_matrix = draw_wise_unit_indicator_M2,
  evaluation_data = model_df2,
  model_name = "M2"
)

saveRDS(
  indicator_summary_M1,
  file.path(
    output_dir,
    paste0(
      "unit_indicator_summary_M1_",
      N_DRAWS,
      "draws.rds"
    )
  ),
  compress = "xz"
)

saveRDS(
  indicator_summary_M2,
  file.path(
    output_dir,
    paste0(
      "unit_indicator_summary_M2_",
      N_DRAWS,
      "draws.rds"
    )
  ),
  compress = "xz"
)


# 5) Connect indicator summary with grid geometry --------------------
#grid_used <- readRDS(
#  file.path(
#    grid_path,
#    paste0(
#      "grid_valid_no_lakes_",
#      TAG_COUNTRY, "_",
#      TAG_RESOLUTION, "_EPSG3006.rds"
#    )
#  )
#)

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

# 6) Plot the unit indicator --------------------------------------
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
      title = paste0(
        model_label,
        ": Posterior mean of the unit-level indicator"
      ),
      subtitle = paste0(
        "Based on ",
        n_draws,
        " joint posterior draws"
      ),
      caption = paste0(
        "Indicator = Intercept + spatial effect + temporal effect. ",
        "M1 and M2 use the same colour scale. ",
        "Colour limits are the pooled 1st and 99th percentiles."
      )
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

message("---------- The end of 0305, maps of grid-indicator (means) are generated. -----------")

# Problem need to be checked
