################################################
# utils_ppc_ecdf.R
# 
# Saving these ecdf related functions outside 
# those operating scripts
#
# based on posterior samples drawn from fitted model (READ 0301)
# Draw individual simulated ECDF comparing with 
# ECDF from the observation 
#
# Each posterior draw produces one complete replicated
# count dataset over all observation units.
#
#################################################
suppressPackageStartupMessages({
  library(dplyr)
  library(tidyr)
  library(purrr)
  library(ggplot2)
  library(inlabru)
})

# 1) Validate unit data --------------------------------------------------
# defence, not necessary for model checking
# if passed we know newdata has all columns needed
# and no replicated units
validate_unit_data <- function(newdata,
                               id_cols = c("year", "grid_id"),
                               response_col = "n_events") {
  
  missing_cols <- setdiff(
    c(id_cols, response_col),
    names(newdata)
  )
  
  if (length(missing_cols) > 0L) {
    stop(
      "The following required columns are missing: ",
      paste(missing_cols, collapse = ", ")
    )
  }
  
  duplicated_units <- newdata |>
    sf::st_drop_geometry() |>
    dplyr::count(
      dplyr::across(dplyr::all_of(id_cols)),
      name = "n"
    ) |>
    dplyr::filter(n > 1L)
  
  if (nrow(duplicated_units) > 0L) {
    stop(
      "newdata contains duplicated unit identifiers. ",
      "Each year × grid_id combination must occur once."
    )
  }
  
  invisible(TRUE)
}

# 2) Vector to an ECDF grid -------------------
# Values above x_cutoff will remain in the denominator
# But the display/evaluation of ECDF after x_cutoff will be stopped
calculate_integer_ecdf <- function(
    values,
    x_cutoff
) {
  
  values <- as.numeric(values)
  values <- values[is.finite(values)]
  
  if (length(values) == 0L) {
    stop("No finite values were supplied to calculate_integer_ecdf().")
  }
  
  if (
    length(x_cutoff) != 1L ||
    !is.numeric(x_cutoff) ||
    !is.finite(x_cutoff) ||
    x_cutoff < 0 ||
    x_cutoff != floor(x_cutoff)
  ) {
    stop("x_cutoff must be one non-negative integer.")
  }
  
  x_grid <- 0:as.integer(x_cutoff)
  
  tibble::tibble(
    x = x_grid,
    cdf = vapply(
      x_grid,
      function(x_value) {
        mean(values <= x_value)
      },
      numeric(1)
    )
  )
}

# 3) Generate posterior predictive ECDFs for one model ----------------------
# replicate_formula must:
# - use posterior components/hyperparameters from the fitted model;
# - generate one integer count per row of newdata
# - return a vector of length nrow(newdata).
#
# inlabru::generate() evaluates replicate_formula once for each
# joint posterior sample

generate_ppc_ecdf_one_model <- function(
    fit,
    newdata,
    replicate_formula,
    model_name,
    response_col = "n_events",
    n_draws = 100L,
    seed = 1L,
    x_cutoff = 20L
) {
  
  if (!inherits(fit, "bru")) {
    warning(
      "Model '", model_name,
      "' does not appear to inherit from class 'bru'."
    )
  }
  
  if (!inherits(replicate_formula, "formula")) {
    stop(
      "replicate_formula must be a formula that generates ",
      "integer posterior predictive counts."
    )
  }
  
  message(
    "Generating posterior predictive replicates for model: ",
    model_name
  )
  
  yrep_wide <- inlabru::generate(
    object = fit,
    newdata = newdata,
    formula = replicate_formula,
    n.samples = n_draws,
    seed = seed
  )
  
  yrep_wide <- as.data.frame(yrep_wide)
  
  if (nrow(yrep_wide) != nrow(newdata)) {
    stop(
      "For model '", model_name, "', generate() returned ",
      nrow(yrep_wide), " rows, but newdata contains ",
      nrow(newdata), " rows."
    )
  }
  
  if (ncol(yrep_wide) != n_draws) {
    stop(
      "For model '", model_name, "', expected ",
      n_draws, " posterior predictive datasets, but received ",
      ncol(yrep_wide), "."
    )
  }
  
  yrep_matrix <- as.matrix(yrep_wide)
  storage.mode(yrep_matrix) <- "numeric"
  
  # EXPAND, to save the replicated data for reproductivity
  colnames(yrep_matrix) <- paste0(
    "draw_",
    seq_len(ncol(yrep_matrix))
  )
  
  unit_data <- newdata |>
    sf::st_drop_geometry() |>
    dplyr::select(
      dplyr::all_of(c("year", "grid_id", response_col))
    ) |>
    dplyr::rename(
      observed = dplyr::all_of(response_col)
    )
  
  yrep_output <- dplyr::bind_cols(
    unit_data,
    tibble::as_tibble(yrep_matrix)
  )
  
  
  
  if (any(!is.finite(yrep_matrix))) {
    stop(
      "Model '", model_name,
      "' generated non-finite posterior predictive values."
    )
  }
  
  if (any(yrep_matrix < 0)) {
    stop(
      "Model '", model_name,
      "' generated negative posterior predictive values."
    )
  }
  
  if (any(yrep_matrix != floor(yrep_matrix))) {
    stop(
      "Model '", model_name,
      "' generated non-integer values. ",
      "replicate_formula must simulate counts from the likelihood, ",
      "not return fitted means."
    )
  }
  
  # Compress every replicated dataset immediately.
  # We do not convert the full N × 100 matrix to a huge long table.
  simulated_ecdf <- purrr::map_dfr(
    seq_len(ncol(yrep_matrix)),
    function(draw_index) {
      
      calculate_integer_ecdf(
        values = yrep_matrix[, draw_index],
        x_cutoff = x_cutoff
      ) |>
        dplyr::mutate(
          model = model_name,
          draw_id = paste0("draw_", draw_index),
          data_type = "Posterior predictive"
        )
    }
  )
  
  observed_values <- newdata |>
    sf::st_drop_geometry() |>
    dplyr::pull(dplyr::all_of(response_col))
  
  observed_ecdf <- calculate_integer_ecdf(
    values = observed_values,
    x_cutoff = x_cutoff
  ) |>
    dplyr::mutate(
      model = model_name,
      draw_id = "observed",
      data_type = "Observed"
    )
  
  ecdf_output <- dplyr::bind_rows(
    simulated_ecdf,
    observed_ecdf
  ) |>
    dplyr::select(
      model,
      draw_id,
      data_type,
      x,
      cdf
    )
  
  list(
    ecdf_grid = ecdf_output,
    posterior_predictive = yrep_output
  )
  # Now the result of generate_ppc_ecdf_one_model() is
  # result$ecdf_grid
  # result$posterior_predictive
}


# 4) Generate posterior predictive ECDFs for all models (EXPANDED)------------------------
generate_ppc_ecdf_all_models <- function(
    model_specs,
    newdata,
    response_col = "n_events",
    n_draws = 100L,
    seed = 1L,
    x_cutoff = 20L
) {
  
  if (
    is.null(names(model_specs)) ||
    any(names(model_specs) == "")
  ) {
    stop("model_specs must be a named list.")
  }
  
  results_by_model <- purrr::imap(
    model_specs,
    function(spec, model_name) {
      
      required_fields <- c(
        "fit",
        "replicate_formula"
      )
      
      missing_fields <- setdiff(
        required_fields,
        names(spec)
      )
      
      if (length(missing_fields) > 0L) {
        stop(
          "Model specification '", model_name,
          "' is missing: ",
          paste(missing_fields, collapse = ", ")
        )
      }
      
      generate_ppc_ecdf_one_model(
        fit = spec$fit,
        newdata = newdata,
        replicate_formula = spec$replicate_formula,
        model_name = model_name,
        response_col = response_col,
        n_draws = n_draws,
        seed = seed,
        x_cutoff = x_cutoff
      )
    }
  )
  
  ecdf_grid <- purrr::map_dfr(
    results_by_model,
    "ecdf_grid"
  )
  
  posterior_predictive <- purrr::map(
    results_by_model,
    "posterior_predictive"
  )
  
  list(
    ecdf_grid = ecdf_grid,
    posterior_predictive = posterior_predictive
  )
}
# 5) Add a point immediately before zero -------------------------------
#
# This makes the jump at zero visible.

add_ecdf_left_point <- function(
    ecdf_grid,
    x_left = -0.5
) {
  
  left_points <- ecdf_grid |>
    dplyr::distinct(
      model,
      draw_id,
      data_type
    ) |>
    dplyr::mutate(
      x = x_left,
      cdf = 0
    )
  
  dplyr::bind_rows(
    left_points,
    ecdf_grid
  ) |>
    dplyr::arrange(
      model,
      draw_id,
      x
    )
}

# 6) Compute a common zoomed y-axis -------------------------------------

compute_ppc_zoom_ylim <- function(
    ecdf_grid,
    pad = 0.03
) {
  
  zero_values <- ecdf_grid |>
    dplyr::filter(x == 0) |>
    dplyr::pull(cdf)
  
  if (length(zero_values) == 0L) {
    return(c(0, 1))
  }
  
  y_lower <- max(
    0,
    min(zero_values, na.rm = TRUE) - pad
  )
  
  c(y_lower, 1)
}



# 7) Plot ---------------------------------------------------------------

plot_ppc_ecdf <- function(
    ecdf_grid,
    x_cutoff,
    title_text = NULL,
    sim_alpha = 0.20,
    simulated_linewidth = 0.35,
    observed_linewidth = 1.2,
    x_left = -0.5,
    zoom_zero = TRUE,
    ylim = NULL,
    pad = 0.03,
    base_size = 13
) {
  
  ecdf_use <- add_ecdf_left_point(
    ecdf_grid = ecdf_grid,
    x_left = x_left
  )
  
  if (zoom_zero && is.null(ylim)) {
    ylim <- compute_ppc_zoom_ylim(
      ecdf_grid = ecdf_grid,
      pad = pad
    )
  }
  
  if (!zoom_zero) {
    ylim <- c(0, 1)
  }
  
  ggplot2::ggplot() +
    ggplot2::geom_step(
      data = ecdf_use |>
        dplyr::filter(data_type == "Posterior predictive"),
      ggplot2::aes(
        x = x,
        y = cdf,
        group = interaction(model, draw_id),
        colour = "Posterior predictive replicates"
      ),
      alpha = sim_alpha,
      linewidth = simulated_linewidth
    ) +
    ggplot2::geom_step(
      data = ecdf_use |>
        dplyr::filter(data_type == "Observed"),
      ggplot2::aes(
        x = x,
        y = cdf,
        group = model,
        colour = "Observed data"
      ),
      linewidth = observed_linewidth
    ) +
    ggplot2::facet_wrap(
      ggplot2::vars(model)
    ) +
    ggplot2::coord_cartesian(
      xlim = c(x_left, x_cutoff),
      ylim = ylim
    ) +
    ggplot2::scale_x_continuous(
      breaks = seq(
        from = 0,
        to = x_cutoff,
        by = if (x_cutoff <= 20) 2 else 5
      )
    ) +
    ggplot2::scale_colour_manual(
      name = NULL,
      values = c(
        "Posterior predictive replicates" = "steelblue",
        "Observed data" = "red"
      )
    ) +
    ggplot2::theme_minimal(
      base_size = base_size
    ) +
    ggplot2::theme(
      legend.position = "bottom",
      panel.grid.minor = ggplot2::element_blank(),
      strip.text = ggplot2::element_text(face = "bold"),
      plot.title = ggplot2::element_text(face = "bold")
    ) +
    ggplot2::labs(
      title = title_text,
      subtitle = paste0(
        "Each thin curve is one complete posterior predictive ",
        "replicate; ECDFs are displayed for thresholds 0–",
        x_cutoff,
        "."
      ),
      x = "Number of reporting events",
      y = "Empirical CDF",
      caption = paste0(
        "Values above ",
        x_cutoff,
        " remain in the ECDF denominator."
      )
    )
}


# 8) 0nbinomial simulator (Archived)-------------------------------------
simulate_zinb_variant0 <- function(
  mu,
  size,
  zero_probability
){
  n <- length(mu)
  
  if(length(size) == 1L){
    size <- rep(size, n)
  }
  
  if(length(zero_probability) == 1L){
    zero_probability <- rep(zero_probability, n)
  }
  
  if(length(size) != n){
    stop("size must have length 1 or length(mu).")
  }
  if(length(zero_probability) != n){
    stop("zero_probability must have length 1 or length(mu).")
  }
  
  if(any(!is.finite(mu)) || any(mu < 0)){
    stop("mu must be finite and non-negative.")
  }
  if(any(!is.finite(size)) || any(size <= 0)){
    stop("size must be finite and positive.")
  }
  
  if (
    any(!is.finite(zero_probability)) ||
    any(zero_probability < 0) ||
    any(zero_probability > 1)
  ) {
    stop("zero_probability must lie between 0 and 1.")
  }
  
  # Draw from the negative-binomial component
  yrep <- stats::rnbinom(
    n = n,
    mu = mu,
    size = size
  )
  
  # Draw structural-zero indicators
  structural_zero <- stats::runif(n) < zero_probability
  
  # Replace the selected observations with structural zeros
  yrep[structural_zero] <- 0L
  
  as.integer(yrep)
}



# 9) NB simulator ----------------------------------

simulate_nb <- function(
  mu, 
  size
){
  n <- length(mu)
  if (length(size) == 1L) {
    size <- rep(size, n)
  }
  
  if (length(size) != n) {
    stop("size must have length 1 or length(mu).")
  }
  
  if (any(!is.finite(mu)) || any(mu < 0)) {
    stop("mu must be finite and non-negative.")
  }
  
  if (any(!is.finite(size)) || any(size <= 0)) {
    stop("size must be finite and positive.")
  }
  
  as.integer(
    stats::rnbinom(
      n = n,
      mu = mu,
      size = size
    )
  )
}
















