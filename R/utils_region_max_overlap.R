#####################################################
# utils_region_max_overlap.R
#
# This is partially the legacy of the previous work.
# It may be further improved in the future.
#
#####################################################

make_swe_regions <- function(crs_proj = 3006) {
  #MAINTAINENCE Sometimes
  swe_lan <- geodata::gadm(
    country = "SWE",
    level = 1,
    path = tempdir()
  ) |>
    sf::st_as_sf() |>
    sf::st_make_valid() |>
    sf::st_transform(crs_proj) |>
    dplyr::mutate(
      region3 = dplyr::case_when(
        NAME_1 %in% c(
          "Norrbotten", "Västerbotten", "Jämtland",
          "Västernorrland", "Gävleborg"
        ) ~ "Norrland",
        
        NAME_1 %in% c(
          "Dalarna", "Värmland", "Orebro", "Örebro",
          "Västmanland", "Uppsala", "Stockholm",
          "Södermanland"
        ) ~ "Svealand",
        
        NAME_1 %in% c(
          "Västra Götaland", "Östergötland", "Jönköping",
          "Kronoberg", "Kalmar", "Gotland",
          "Blekinge", "Skåne", "Halland"
        ) ~ "Götaland",
        
        TRUE ~ NA_character_
      )
    )
  
  if (any(is.na(swe_lan$region3))) {
    print(
      swe_lan |>
        sf::st_drop_geometry() |>
        dplyr::filter(is.na(region3)) |>
        dplyr::select(NAME_1)
    )
    stop("Some counties were not assigned.")
  }
  
  regions3 <- swe_lan |>
    dplyr::group_by(region3) |>
    dplyr::summarise(.groups = "drop") |>
    sf::st_make_valid() |>
    sf::st_buffer(0) |>
    sf::st_collection_extract("POLYGON") |>
    sf::st_make_valid()
  
  regions3
}




assign_grid_to_region_drop_boundary <- function(grid_sf,
                                                regions_sf,
                                                grid_id_var = "grid_id",
                                                region_var = "region3",
                                                keep_threshold = 0.999) {
  
  grid_use <- grid_sf |>
    sf::st_make_valid()
  
  regions_use <- regions_sf |>
    sf::st_make_valid() |>
    sf::st_transform(sf::st_crs(grid_use))
  
  # 1. preliminary area of each grid
  grid_area <- grid_use
  grid_area$grid_area_for_region <- as.numeric(sf::st_area(sf::st_geometry(grid_area)))
  
  grid_area <- grid_area |>
    sf::st_drop_geometry() |>
    dplyr::select(
      dplyr::all_of(grid_id_var),
      grid_area_for_region
    )
  
  # 2. intersection between grid and land
  inter <- sf::st_intersection(
    grid_use |> dplyr::select(dplyr::all_of(grid_id_var)),
    regions_use |> dplyr::select(dplyr::all_of(region_var))
  )
  

  inter$inter_area <- as.numeric(sf::st_area(sf::st_geometry(inter)))
  
  inter_tbl <- inter |>
    sf::st_drop_geometry() |>
    dplyr::left_join(grid_area, by = grid_id_var)
  
  # 3. For each grid, see its largest ratio in which region(land)
  region_key <- inter_tbl |>
    dplyr::group_by(
      .data[[grid_id_var]],
      .data[[region_var]]
    ) |>
    dplyr::summarise(
      inter_area = sum(inter_area, na.rm = TRUE),
      grid_area_for_region = dplyr::first(grid_area_for_region),
      .groups = "drop"
    ) |>
    dplyr::mutate(
      area_share = inter_area / grid_area_for_region
    ) |>
    dplyr::group_by(.data[[grid_id_var]]) |>
    dplyr::arrange(dplyr::desc(area_share), .by_group = TRUE) |>
    dplyr::summarise(
      region3 = dplyr::first(.data[[region_var]]),
      max_share = dplyr::first(area_share),
      n_regions_touched = dplyr::n(),
      keep_for_region_aggregation = max_share >= keep_threshold,
      .groups = "drop"
    )
  
  region_key
}

# NOT USED
compute_region_eta <- function(map_all,
                               grid_region_key,
                               eta_var = "fit_A",
                               weight_var = "A_land_no_lakes_km2",
                               year_var = "year") {
  
  map_all |>
    left_join(
      grid_region_key |>
        filter(keep_for_region_aggregation) |>
        select(grid_id, region3),
      by = "grid_id"
    ) |>
    filter(!is.na(region3)) |>
    st_drop_geometry() |>
    filter(
      is.finite(.data[[eta_var]]),
      is.finite(.data[[weight_var]]),
      .data[[weight_var]] > 0
    ) |>
    group_by(region3, .data[[year_var]]) |>
    summarise(
      indicator_eta = sum(.data[[weight_var]] * .data[[eta_var]], na.rm = TRUE) /
        sum(.data[[weight_var]], na.rm = TRUE),
      total_weight_km2 = sum(.data[[weight_var]], na.rm = TRUE),
      n_grid = n(),
      .groups = "drop"
    ) |>
    rename(year = all_of(year_var))
}

# NOT USED
plot_region_eta_trend <- function(region_eta) {
  ggplot(region_eta, aes(x = year, y = indicator_eta, color = region3)) +
    geom_line(linewidth = 1) +
    geom_point(size = 2) +
    theme_minimal() +
    labs(
      title = "Regional human-nature indicator",
      x = "Year",
      y = "Area-weighted mean eta",
      color = "Region"
    )
}

## ------------------ After meeting, several new features -----------------------
make_grid_land_key <- function(grid_region_key,
                               region_var = "region3",
                               keep_var = "keep_for_region_aggregation",
                               boundary_label = "Boundary_drop") {
  grid_region_key |>
    dplyr::transmute(
      grid_id = grid_id,
      region3 = .data[[region_var]],
      keep_for_region_aggregation = .data[[keep_var]],
      max_share = max_share,
      n_regions_touched = n_regions_touched,
      land = dplyr::if_else(
        .data[[keep_var]],
        .data[[region_var]],
        boundary_label
      )
    )
} # grid -> land table making

# NOT USED
#Add land label to mean eta data in each year at each grid
combine_mean_eta_maps <- function(map_list,
                                  grid_land_key,
                                  eta_var = "fit_A") {
  
  out <- dplyr::bind_rows(
    lapply(names(map_list), function(yr) {
      x <- map_list[[yr]]
      geom_col <- attr(x, "sf_column")
      
      x |>
        dplyr::mutate(
          year = as.integer(yr),
          eta_mean = .data[[eta_var]]
        ) |>
        dplyr::select(
          dplyr::any_of(c(
            "grid_id",
            "A_s_km2",
            "A_land_no_lakes_km2",
            "year",
            "eta_mean",
            geom_col
          ))
        ) |>
        dplyr::left_join(grid_land_key, by = "grid_id")
    })
  )
  
  out
}
# --------------- New feature 1, about boxplots ------------------------

# NOT USED
#Easier for comparison
compute_common_eta_ylim <- function(eta_mean_grid_all,
                                    land_levels = c("Götaland", "Svealand", "Norrland"),
                                    eta_var = "eta_mean",
                                    pad_prop = 0.05,
                                    use_quantile = FALSE,
                                    probs = c(0.01, 0.99)) {
  
  df <- eta_mean_grid_all |>
    sf::st_drop_geometry() |>
    dplyr::filter(
      land %in% land_levels,
      is.finite(.data[[eta_var]])
    )
  
  vals <- df[[eta_var]]
  
  if (length(vals) == 0) {
    stop("No finite eta values found for computing common ylim.")
  }
  
  if (use_quantile) {
    lim <- as.numeric(stats::quantile(vals, probs = probs, na.rm = TRUE))
  } else {
    lim <- range(vals, na.rm = TRUE)
  }
  
  pad <- diff(lim) * pad_prop
  
  if (pad == 0) {
    pad <- abs(lim[1]) * pad_prop
  }
  
  lim + c(-pad, pad)
}


plot_land_boxplot_one_year <- function(eta_mean_grid_all,
                                       year_use,
                                       land_levels = c("Götaland", "Svealand", "Norrland"),
                                       ylim = NULL) {
  
  df <- eta_mean_grid_all |>
    sf::st_drop_geometry() |>
    dplyr::filter(
      year == year_use,
      land %in% land_levels,
      is.finite(eta_mean)
    ) |>
    dplyr::mutate(
      land = factor(land, levels = land_levels)
    )
  
  p <- ggplot(df, aes(x = land, y = eta_mean, fill = land)) +
    geom_boxplot(width = 0.7, outlier.alpha = 0.25) +
    theme_minimal() +
    labs(
      title = paste0("Variability of grid-scale indicator by land (", year_use, ")"),
      x = "Land",
      y = "Mean eta"
    )
  if (!is.null(ylim)) {
    p <- p + coord_cartesian(ylim = ylim)
  }
  
  p
}

# Now saving boxplots across all years
# NOT USED, OUTDATED
save_land_boxplots_all_years <- function(eta_mean_grid_all,
                                         out_dir = "data/outputs/figures/ver0_5/boxplots_land",
                                         years = sort(unique(eta_mean_grid_all$year)),
                                         land_levels = c("Götaland", "Svealand", "Norrland"),
                                         use_quantile_limits = FALSE,
                                         probs = c(0.01, 0.99),
                                         pad_prop = 0.05) {
  
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
  
  common_ylim <- compute_common_eta_ylim(
    eta_mean_grid_all = eta_mean_grid_all,
    land_levels = land_levels,
    eta_var = "eta_mean",
    pad_prop = pad_prop,
    use_quantile = use_quantile_limits,
    probs = probs
  )
  
  message("Common y limits: ", paste(round(common_ylim, 4), collapse = " to "))
  
  for (yr in years) {
    p <- plot_land_boxplot_one_year(
      eta_mean_grid_all = eta_mean_grid_all,
      year_use = yr,
      land_levels = land_levels,
      ylim = common_ylim
    )
    
    ggsave(
      filename = file.path(out_dir, paste0("boxplot_land_eta_", yr, ".pdf")),
      plot = p,
      width = 6,
      height = 4.5
    )
    
    ggsave(
      filename = file.path(out_dir, paste0("boxplot_land_eta_", yr, ".png")),
      plot = p,
      width = 6,
      height = 4.5,
      dpi = 300
    )
  }
  
  invisible(common_ylim)
}

# NOT USED
make_unit_index_df <- function(eta_mean_grid_all) {
  eta_mean_grid_all |>
    sf::st_drop_geometry() |>
    dplyr::select(
      grid_id,
      year,
      A_s_km2,
      A_land_no_lakes_km2,
      land,
      keep_for_region_aggregation
    )
}

# LEGACY, RETAINED FOR COMPATIBILITY WITH OLD SCRIPTS
build_eta_samples_wide <- function(sample_mat,
                                   unit_index_df,
                                   draw_prefix = "eta_s") {
  
  if (nrow(sample_mat) != nrow(unit_index_df)) {
    stop(
      "sample_mat row number does not match unit_index_df row number. ",
      "nrow(sample_mat) = ", nrow(sample_mat),
      ", nrow(unit_index_df) = ", nrow(unit_index_df)
    )
  }
  
  colnames(sample_mat) <- sprintf("%s%03d", draw_prefix, seq_len(ncol(sample_mat)))
  
  dplyr::bind_cols(
    unit_index_df,
    as.data.frame(sample_mat)
  )
}

# LEGACY, RETAINED FOR COMPATIBILITY WITH OLD SCRIPTS
eta_samples_wide_to_long <- function(eta_samples_wide,
                                     draw_prefix = "eta_s") {
  sample_cols <- grep(
    paste0("^", draw_prefix),
    names(eta_samples_wide),
    value = TRUE
  )
  
  eta_samples_wide |>
    tidyr::pivot_longer(
      cols = dplyr::all_of(sample_cols),
      names_to = "draw_id",
      values_to = "eta_sample"
    )
}

# LEGACY, RETAINED FOR COMPATIBILITY WITH OLD SCRIPTS
# 100 regional + national indicators
compute_indicator_draws <- function(eta_samples_wide,
                                    weight_var = "A_land_no_lakes_km2",
                                    land_var = "land",
                                    regional_lands = c("Götaland", "Svealand", "Norrland"),
                                    boundary_label = "Boundary_drop",
                                    national_name = "Sweden",
                                    national_include_boundary = TRUE,
                                    draw_prefix = "eta_s") {
  
  long_df <- eta_samples_wide_to_long(
    eta_samples_wide,
    draw_prefix = draw_prefix
  ) |>
    dplyr::filter(
      is.finite(.data[[weight_var]]),
      .data[[weight_var]] > 0,
      is.finite(eta_sample)
    )
  
  # 1) regional indicators: no boundary grids
  regional_draws <- long_df |>
    dplyr::filter(.data[[land_var]] %in% regional_lands) |>
    dplyr::group_by(draw_id, year, area = .data[[land_var]]) |>
    dplyr::summarise(
      indicator_eta = sum(.data[[weight_var]] * eta_sample, na.rm = TRUE) /
        sum(.data[[weight_var]], na.rm = TRUE),
      .groups = "drop"
    ) |>
    dplyr::mutate(level = "Regional")
  
  # 2) national indicator
  national_source <- if (national_include_boundary) {
    long_df
  } else {
    long_df |>
      dplyr::filter(.data[[land_var]] != boundary_label)
  }
  
  national_draws <- national_source |>
    dplyr::group_by(draw_id, year) |>
    dplyr::summarise(
      indicator_eta = sum(.data[[weight_var]] * eta_sample, na.rm = TRUE) /
        sum(.data[[weight_var]], na.rm = TRUE),
      .groups = "drop"
    ) |>
    dplyr::mutate(
      area = national_name,
      level = "National"
    )
  
  dplyr::bind_rows(national_draws, regional_draws)
}

# Upgraded, now it can do the summary to the combination of two models
summarise_indicator_draws <- function(
    indicator_draws,
    probs = c(0.025, 0.975)
) {
  
  grouping_vars <- c(
    intersect("model", names(indicator_draws)),
    "area",
    "level",
    "year"
  )
  
  indicator_draws |>
    dplyr::group_by(
      dplyr::across(
        dplyr::all_of(grouping_vars)
      )
    ) |>
    dplyr::summarise(
      indicator_mean =
        mean(
          indicator_eta,
          na.rm = TRUE
        ),
      
      indicator_sd =
        stats::sd(
          indicator_eta,
          na.rm = TRUE
        ),
      
      ci_low =
        as.numeric(
          stats::quantile(
            indicator_eta,
            probs[1],
            na.rm = TRUE
          )
        ),
      
      ci_high =
        as.numeric(
          stats::quantile(
            indicator_eta,
            probs[2],
            na.rm = TRUE
          )
        ),
      
      iqr_low =
        as.numeric(
          stats::quantile(
            indicator_eta,
            0.25,
            na.rm = TRUE
          )
        ),
      
      iqr_high =
        as.numeric(
          stats::quantile(
            indicator_eta,
            0.75,
            na.rm = TRUE
          )
        ),
      
      n_draw =
        dplyr::n(),
      
      total_weight_km2 =
        dplyr::first(
          total_weight_km2
        ),
      
      n_grid =
        dplyr::first(
          n_grid
        ),
      
      .groups = "drop"
    )
}

plot_indicator_uncertainty <- function(indicator_summary,
                                       style = c("ribbon", "errorbar"),
                                       interval = c("ci95", "sd", "iqr")) {
  
  style <- match.arg(style)
  interval <- match.arg(interval)
  
  df <- indicator_summary
  
  if (interval == "ci95") {
    df <- df |>
      dplyr::mutate(
        y_low = ci_low,
        y_high = ci_high
      )
  } else if (interval == "sd") {
    df <- df |>
      dplyr::mutate(
        y_low = indicator_mean - indicator_sd,
        y_high = indicator_mean + indicator_sd
      )
  } else if (interval == "iqr") {
    df <- df |>
      dplyr::mutate(
        y_low = iqr_low,
        y_high = iqr_high
      )
  }
  
  p <- ggplot(df, aes(x = year, y = indicator_mean, color = area, group = area))
  
  if (style == "ribbon") {
    p <- p +
      geom_ribbon(
        aes(ymin = y_low, ymax = y_high, fill = area),
        alpha = 0.15,
        colour = NA
      )
  } else if (style == "errorbar") {
    p <- p +
      geom_errorbar(
        aes(ymin = y_low, ymax = y_high),
        width = 0.12,
        alpha = 0.8
      )
  }
  
  p +
    geom_line(aes(linetype = level), linewidth = 1) +
    geom_point(size = 2) +
    theme_minimal() +
    labs(
      #title = "National and regional area-weighted eta with uncertainty",
      x = "Year",
      y = "Indicator",
      color = "Area",
      fill = "Area",
      linetype = "Level"
    )
}

# Adding more functions for paper_public --------------------------


compute_indicator_draws_matrix <- function(
    indicator_mat,
    unit_df,
    grid_region_key,
    model_name = NULL,
    grid_id_var = "grid_id",
    year_var = "year",
    weight_var = "A_valid_km2",
    region_var = "region3",
    keep_var = "keep_for_region_aggregation",
    regional_lands = c(
      "Götaland",
      "Svealand",
      "Norrland"
    ),
    include_national = TRUE,
    national_name = "Sweden",
    national_include_boundary = TRUE
) {
  
  if (!is.matrix(indicator_mat)) {
    stop("indicator_mat must be a matrix.")
  }
  
  if (nrow(indicator_mat) != nrow(unit_df)) {
    stop(
      "indicator_mat and unit_df have different row numbers."
    )
  }
  
  # Add regional information without changing row order
  unit_use <- unit_df |>
    dplyr::mutate(
      .row_id = dplyr::row_number()
    ) |>
    dplyr::left_join(
      grid_region_key |>
        dplyr::select(
          dplyr::all_of(c(
            grid_id_var,
            region_var,
            keep_var
          ))
        ),
      by = grid_id_var
    ) |>
    dplyr::arrange(.row_id)
  
  if (any(unit_use$.row_id != seq_len(nrow(unit_use)))) {
    stop("Row order changed after joining regional information.")
  }
  
  weights <- unit_use[[weight_var]]
  
  valid_weight <-
    is.finite(weights) &
    weights > 0
  
  # Helper: aggregate a selected set of matrix rows
  aggregate_rows <- function(
    row_keep,
    area_values,
    level_value
  ) {
    
    mat_use <- indicator_mat[
      row_keep,
      ,
      drop = FALSE
    ]
    
    df_use <- unit_use[
      row_keep,
      ,
      drop = FALSE
    ]
    
    weights_use <- df_use[[weight_var]]
    
    group_factor <- interaction(
      area_values,
      df_use[[year_var]],
      drop = TRUE,
      lex.order = TRUE
    )
    
    group_id <- as.integer(group_factor)
    
    weighted_sum <- rowsum(
      mat_use * weights_use,
      group = group_id,
      reorder = FALSE
    )
    
    weight_sum <- as.numeric(
      rowsum(
        weights_use,
        group = group_id,
        reorder = FALSE
      )
    )
    
    draw_matrix <- weighted_sum / weight_sum
    
    group_key <- tibble::tibble(
      group_id = group_id,
      area = area_values,
      year = df_use[[year_var]],
      weight = weights_use
    ) |>
      dplyr::group_by(group_id) |>
      dplyr::summarise(
        area = dplyr::first(area),
        year = dplyr::first(year),
        total_weight_km2 = sum(weight),
        n_grid = dplyr::n(),
        .groups = "drop"
      ) |>
      dplyr::arrange(group_id)
    
    draw_df <- as.data.frame(draw_matrix)
    
    names(draw_df) <- paste0(
      "draw_",
      seq_len(ncol(draw_df))
    )
    
    dplyr::bind_cols(
      group_key,
      draw_df
    ) |>
      tidyr::pivot_longer(
        cols = dplyr::starts_with("draw_"),
        names_to = "draw_id",
        values_to = "indicator_eta"
      ) |>
      dplyr::mutate(
        draw_id = as.integer(
          sub("^draw_", "", draw_id)
        ),
        level = level_value,
        model = model_name
      )
  }
  
  # Regional results: boundary grids excluded
  regional_keep <-
    valid_weight &
    unit_use[[keep_var]] &
    unit_use[[region_var]] %in% regional_lands
  
  regional_draws <- aggregate_rows(
    row_keep = regional_keep,
    area_values =
      unit_use[[region_var]][regional_keep],
    level_value = "Regional"
  )
  
  # National results
  if (include_national) {
    
    national_keep <- valid_weight
    
    if (!national_include_boundary) {
      national_keep <-
        national_keep &
        unit_use[[keep_var]]
    }
    
    national_draws <- aggregate_rows(
      row_keep = national_keep,
      area_values =
        rep(
          national_name,
          sum(national_keep)
        ),
      level_value = "National"
    )
    
    result <- dplyr::bind_rows(
      national_draws,
      regional_draws
    )
    
  } else {
    result <- regional_draws
  }
  
  result |>
    dplyr::select(
      dplyr::any_of("model"),
      level,
      area,
      year,
      draw_id,
      indicator_eta,
      total_weight_km2,
      n_grid
    ) |>
    dplyr::arrange(
      level,
      area,
      year,
      draw_id
    )
}






# -----------------------------------------------------------------------------
# New features about keeping the boundary grids.
# Winner-takes-all regional assignment for boundary grids
# Every grid that intersects one or more regions is assigned completely to the
# region with the largest intersection-area share. Boundary grids are NOT
# dropped from regional aggregation.
# -----------------------------------------------------------------------------
assign_grid_to_region_max_overlap <- function(grid_sf,
                                              regions_sf,
                                              grid_id_var = "grid_id",
                                              region_var = "region3") {

  grid_use <- grid_sf |>
    sf::st_make_valid()

  regions_use <- regions_sf |>
    sf::st_make_valid() |>
    sf::st_transform(sf::st_crs(grid_use))

  # 1. Total area of each grid (used only to report the winning share)
  grid_area <- grid_use
  grid_area$grid_area_for_region <- as.numeric(
    sf::st_area(sf::st_geometry(grid_area))
  )

  grid_area <- grid_area |>
    sf::st_drop_geometry() |>
    dplyr::select(
      dplyr::all_of(grid_id_var),
      grid_area_for_region
    )

  # 2. Intersection area between each grid and each region
  inter <- sf::st_intersection(
    grid_use |>
      dplyr::select(dplyr::all_of(grid_id_var)),
    regions_use |>
      dplyr::select(dplyr::all_of(region_var))
  )

  inter$inter_area <- as.numeric(
    sf::st_area(sf::st_geometry(inter))
  )

  inter_tbl <- inter |>
    sf::st_drop_geometry() |>
    dplyr::left_join(grid_area, by = grid_id_var)

  # 3. Winner-takes-all assignment:
  #    assign the WHOLE grid to the region with the largest overlap.
  #    In an exact tie, region name is used as a deterministic tie-breaker.
  region_key <- inter_tbl |>
    dplyr::group_by( # avoid possible shatters
      .data[[grid_id_var]],
      .data[[region_var]]
    ) |>
    dplyr::summarise(
      inter_area = sum(inter_area, na.rm = TRUE),
      grid_area_for_region = dplyr::first(grid_area_for_region), # if different fragments appear, first() helps keep only one area needed.
      .groups = "drop"
    ) |>
    dplyr::mutate(
      area_share = inter_area / grid_area_for_region
    ) |>
    dplyr::group_by(.data[[grid_id_var]]) |>
    dplyr::arrange(
      dplyr::desc(area_share),
      .data[[region_var]],
      .by_group = TRUE
    ) |>
    dplyr::summarise(
      # Use the requested region_var name rather than hard-coding region3.
      !!region_var := dplyr::first(.data[[region_var]]),
      max_share = dplyr::first(area_share),
      n_regions_touched = dplyr::n(),
      # Diagnostic flag only. It is NOT used to remove grids.
      is_boundary_grid = n_regions_touched > 1L,
      .groups = "drop"
    )

  region_key
}


# -----------------------------------------------------------------------------
# Draw-wise regional aggregation using winner-takes-all grid assignment.
# All grids with a regional assignment are included in regional weighted means,
# including grids crossing regional boundaries.
# -----------------------------------------------------------------------------
compute_indicator_draws_matrix_max_overlap <- function(
    indicator_mat,
    unit_df,
    grid_region_key,
    model_name = NULL,
    grid_id_var = "grid_id",
    year_var = "year",
    weight_var = "A_valid_km2",
    region_var = "region3",
    regional_lands = c(
      "Götaland",
      "Svealand",
      "Norrland"
    ),
    include_national = TRUE,
    national_name = "Sweden"
) {

  if (!is.matrix(indicator_mat)) {
    stop("indicator_mat must be a matrix.")
  }

  if (nrow(indicator_mat) != nrow(unit_df)) {
    stop("indicator_mat and unit_df have different row numbers.")
  }

  # Add winner-takes-all regional assignment without changing row order.
  unit_use <- unit_df |>
    dplyr::mutate(.row_id = dplyr::row_number()) |>
    dplyr::left_join(
      grid_region_key |>
        dplyr::select(
          dplyr::all_of(c(grid_id_var, region_var))
        ),
      by = grid_id_var
    ) |>
    dplyr::arrange(.row_id)

  if (any(unit_use$.row_id != seq_len(nrow(unit_use)))) {
    stop("Row order changed after joining regional information.")
  }

  weights <- unit_use[[weight_var]]

  valid_weight <-
    is.finite(weights) &
    weights > 0

  # Helper: same weighted-mean calculation as the original implementation.
  aggregate_rows <- function(row_keep,
                             area_values,
                             level_value) {

    mat_use <- indicator_mat[
      row_keep,
      ,
      drop = FALSE
    ]

    df_use <- unit_use[
      row_keep,
      ,
      drop = FALSE
    ]

    weights_use <- df_use[[weight_var]]

    group_factor <- interaction(
      area_values,
      df_use[[year_var]],
      drop = TRUE,
      lex.order = TRUE
    )

    group_id <- as.integer(group_factor)

    weighted_sum <- rowsum(
      mat_use * weights_use,
      group = group_id,
      reorder = FALSE
    )

    weight_sum <- as.numeric(
      rowsum(
        weights_use,
        group = group_id,
        reorder = FALSE
      )
    )

    draw_matrix <- weighted_sum / weight_sum

    group_key <- tibble::tibble(
      group_id = group_id,
      area = area_values,
      year = df_use[[year_var]],
      weight = weights_use
    ) |>
      dplyr::group_by(group_id) |>
      dplyr::summarise(
        area = dplyr::first(area),
        year = dplyr::first(year),
        total_weight_km2 = sum(weight),
        n_grid = dplyr::n(),
        .groups = "drop"
      ) |>
      dplyr::arrange(group_id)

    draw_df <- as.data.frame(draw_matrix)

    names(draw_df) <- paste0(
      "draw_",
      seq_len(ncol(draw_df))
    )

    dplyr::bind_cols(group_key, draw_df) |>
      tidyr::pivot_longer(
        cols = dplyr::starts_with("draw_"),
        names_to = "draw_id",
        values_to = "indicator_eta"
      ) |>
      dplyr::mutate(
        draw_id = as.integer(sub("^draw_", "", draw_id)),
        level = level_value,
        model = model_name
      )
  }

  # Regional results:
  # IMPORTANT DIFFERENCE FROM compute_indicator_draws_matrix():
  # no keep_var / boundary filter is applied here.
  regional_keep <-
    valid_weight &
    !is.na(unit_use[[region_var]]) &
    unit_use[[region_var]] %in% regional_lands

  regional_draws <- aggregate_rows(
    row_keep = regional_keep,
    area_values = unit_use[[region_var]][regional_keep],
    level_value = "Regional"
  )

  if (include_national) {
    # National result is unchanged conceptually: all valid grids are included.
    national_keep <- valid_weight

    national_draws <- aggregate_rows(
      row_keep = national_keep,
      area_values = rep(national_name, sum(national_keep)),
      level_value = "National"
    )

    result <- dplyr::bind_rows(
      national_draws,
      regional_draws
    )
  } else {
    result <- regional_draws
  }

  result |>
    dplyr::select(
      dplyr::any_of("model"),
      level,
      area,
      year,
      draw_id,
      indicator_eta,
      total_weight_km2,
      n_grid
    ) |>
    dplyr::arrange(
      level,
      area,
      year,
      draw_id
    )
}
