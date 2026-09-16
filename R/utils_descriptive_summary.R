#############################################
# utils_descriptive_summary.R
#
# This is to generate a descriptive summary of Y_{s,t} and A_s
# Operating in 0402
#
##############################################


make_descriptive_summary <- function(
    df,
    resolution_label,
    count_col = "n_events",
    grid_id_col = "grid_id",
    area_col = "A_valid_km2"
) {
  
  # Y_{s,t}: space-time observations
  y_summary <- df |>
    summarise(
      resolution = resolution_label,
      n_obs = n(),
      zero_pct = 100 * mean(.data[[count_col]] == 0, na.rm = TRUE),
      low_pct = 100 * mean(.data[[count_col]] <= 1, na.rm = TRUE), # 0 or 1
      
      q1 = quantile(.data[[count_col]], 0.25, na.rm = TRUE),
      median = median(.data[[count_col]], na.rm = TRUE),
      q3 = quantile(.data[[count_col]], 0.75, na.rm = TRUE),
      max = max(.data[[count_col]], na.rm = TRUE),
      
      nonzero_mean = mean(
        .data[[count_col]][.data[[count_col]] > 0],
        na.rm = TRUE
      ),
      
      nonzero_sd = sd(
        .data[[count_col]][.data[[count_col]] > 0],
        na.rm = TRUE
      ),
      
      nonzero_q1 = quantile(
        .data[[count_col]][.data[[count_col]] > 0],
        probs = 0.25,
        na.rm = TRUE
      ),
      
      nonzero_median = median(
        .data[[count_col]][.data[[count_col]] > 0],
        na.rm = TRUE
      ),
      
      
      
      nonzero_q3 = quantile(
        .data[[count_col]][.data[[count_col]] > 0],
        probs = 0.75,
        na.rm = TRUE
      ) 
      
    )
  
  
  # A_s: unique retained spatial cells
  area_summary <- df |>
    distinct(
      .data[[grid_id_col]],
      .data[[area_col]]
    ) |>
    summarise(
      n_grids = n(),
      area_min = min(.data[[area_col]], na.rm = TRUE),
      area_q1 = quantile(.data[[area_col]], 0.25, na.rm = TRUE),
      area_median = median(.data[[area_col]], na.rm = TRUE),
      area_q3 = quantile(.data[[area_col]], 0.75, na.rm = TRUE),
      area_max = max(.data[[area_col]], na.rm = TRUE),
      area_mean = mean(.data[[area_col]], na.rm = TRUE),
      area_sd = sd(.data[[area_col]], na.rm = TRUE)
    )
  
  
  bind_cols(
    y_summary,
    area_summary
  )
}


