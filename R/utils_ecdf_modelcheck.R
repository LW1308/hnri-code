################################################
# utils_ecdf_modelcheck.R
# 
# Saving these ecdf related functions outside 
# those operating scripts
#
# based on posterior samples drawn from fitted model
# Draw individual simulated ECDF comparing with 
# ECDF from the observation 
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

# 2) Generate posterior draws of unit level means for one model ----------------
generate_mean_draws_one_model <- function(
  fit, newdata,
  mean_formula, model_name,
  n_draws = 100L,
  seed = 1L,
  id_cols = c("year", "grid_id")
){
  
  if(!inherits(fit, "bru")){
    warning(
      "MODEL '", model_name,
      "' does not appear to inherit from class bru."
    )
  }
  
  if (!inherits(mean_formula, "formula")) {
    stop("mean_formula must be a formula, such as ~ exp(Intercept + spatial).")
  }
  
  # rows = units in newdata
  # columns = posterior draws
  draws_wide <- inlabru::generate(
    object = fit,
    newdata = newdata,
    formula = mean_formula,
    n.samples = n_draws,
    seed = seed
  )
  
  draws_wide <- as.data.frame(draws_wide)
  
  if (nrow(draws_wide) != nrow(newdata)) {
    stop(
      "For model '", model_name, "', generate() returned ",
      nrow(draws_wide), " rows, but newdata has ",
      nrow(newdata), " rows."
    )
  }
  
  if (ncol(draws_wide) != n_draws) {
    warning(
      "Expected ", n_draws, " draws for model '",
      model_name, "', but received ", ncol(draws_wide), "."
    )
  }
  
  names(draws_wide) <- paste0(
    "draw_",
    seq_len(ncol(draws_wide))
  )
  
  unit_ids <- newdata |>
    sf::st_drop_geometry() |>
    dplyr::select(dplyr::all_of(id_cols)) |>
    dplyr::mutate(unit_row = dplyr::row_number())
  
  draws_long <- dplyr::bind_cols(
    unit_ids,
    draws_wide
  ) |>
    tidyr::pivot_longer(
      cols = dplyr::starts_with("draw_"),
      names_to = "draw",
      values_to = "fitted_mean"
    ) |>
    dplyr::mutate(
      draw = as.integer(
        sub("^draw_", "", draw)
      ),
      model = model_name
    ) |>
    dplyr::select(
      model,
      draw,
      unit_row,
      dplyr::all_of(id_cols),
      fitted_mean
    )
  
  if (any(!is.finite(draws_long$fitted_mean))) {
    warning(
      "Model '", model_name,
      "' produced non-finite fitted means."
    )
  }
  
  if (any(draws_long$fitted_mean < 0, na.rm = TRUE)) {
    warning(
      "Model '", model_name,
      "' produced negative fitted means."
    )
  }
  
  draws_long
}


# 3) Run all models ---------------------------------------------------------
generate_mean_draws_all_models <- function(
  model_specs, #specifications
  newdata, 
  n_draws = 100L,
  seed = 1L,
  id_cols = c("year", "grid_id")
){
  if(is.null(names(model_specs)) ||
     any(names(model_specs) == "")){
    stop("model_specs must be a named list.")
  }
  
  purrr::imap_dfr(
    model_specs,
    function(spec, model_name){
      required_fields <- c("fit", "mean_formula")
      missing_fields <- setdiff(
        required_fields,
        names(spec)
      )
      
      if(length(missing_fields) > 0L){
        stop(
          "Model specification '", model_name,
          "' is missing: ",
          paste(missing_fields, collapse = ", ")
        )
      }
      generate_mean_draws_one_model(
        fit = spec$fit,
        newdata = newdata,
        mean_formula = spec$mean_formula,
        model_name = model_name,
        n_draws = n_draws,
        seed = seed,
        id_cols = id_cols
      )
    }
  )
}


# 4) Prepare observed values ----------------------------------------------
prepare_observed_ecdf_data <- function(
    newdata,
    model_names,
    response_col = "n_events",
    id_cols = c("year", "grid_id")
) {
  
  observed <- newdata |>
    sf::st_drop_geometry() |>
    dplyr::select(
      dplyr::all_of(id_cols),
      observed = dplyr::all_of(response_col)
    )
  
  tidyr::crossing(
    model = model_names,
    observed
  )
}

# 5) Plot fitted mean ECDFs and the observed ECDF, 100 fitted-mean by default ---------
plot_mean_ecdf_comparison <- function(
    mean_draws,
    observed_data,
    x_cutoff = NULL,
    prediction_alpha = 0.12,
    prediction_linewidth = 0.35,
    observed_linewidth = 1.1,
    free_x = FALSE
) {
  
  # Rebuild model identifiers as clean character vectors
  mean_model <- if (is.factor(mean_draws$model)) {
    levels(mean_draws$model)[unclass(mean_draws$model)]
  } else {
    as.character(mean_draws$model)
  }
  
  observed_model <- if (is.factor(observed_data$model)) {
    levels(observed_data$model)[unclass(observed_data$model)]
  } else {
    as.character(observed_data$model)
  }
  
  mean_draws_use <- mean_draws |>
    dplyr::mutate(
      model = mean_model,
      draw = as.integer(draw)
    ) |>
    dplyr::filter(
      is.finite(fitted_mean),
      !is.na(model),
      !is.na(draw)
    )
  
  observed_data_use <- observed_data |>
    dplyr::mutate(
      model = observed_model
    ) |>
    dplyr::filter(
      is.finite(observed),
      !is.na(model)
    )
  
  if (!is.null(x_cutoff)) {
    if (
      length(x_cutoff) != 1L ||
      !is.numeric(x_cutoff) ||
      !is.finite(x_cutoff)
    ) {
      stop("x_cutoff must be one finite numeric value.")
    }
    
    mean_draws_use <- mean_draws_use |>
      dplyr::filter(fitted_mean <= x_cutoff)
    
    observed_data_use <- observed_data_use |>
      dplyr::filter(observed <= x_cutoff)
  }
  
  subtitle_text <- paste0(
    "Thin lines: posterior draws of unit-level fitted means; ",
    "thick line: observed counts"
  )
  
  if (!is.null(x_cutoff)) {
    subtitle_text <- paste0(
      subtitle_text,
      ". ECDFs are conditional on values <= ",
      x_cutoff,
      "."
    )
  }
  
  ggplot2::ggplot() +
    ggplot2::stat_ecdf(
      data = mean_draws_use,
      ggplot2::aes(
        x = fitted_mean,
        group = paste(model, draw, sep = "_")
      ),
      colour = "grey45",
      alpha = prediction_alpha,
      linewidth = prediction_linewidth,
      pad = TRUE
    ) +
    ggplot2::stat_ecdf(
      data = observed_data_use,
      ggplot2::aes(
        x = observed,
        group = model
      ),
      colour = "black",
      linewidth = observed_linewidth,
      pad = TRUE
    ) +
    ggplot2::facet_wrap(
      ggplot2::vars(model),
      scales = if (free_x) "free_x" else "fixed"
    ) +
    ggplot2::labs(
      x = "Count / fitted conditional mean",
      y = "Empirical cumulative probability",
      title = "Observed counts and posterior draws of fitted means",
      subtitle = subtitle_text,
      caption = if (!is.null(x_cutoff)) {
        paste0("Truncation cutoff: ", x_cutoff)
      } else {
        NULL
      }
    ) +
    ggplot2::theme_minimal() +
    ggplot2::theme(
      panel.grid.minor = ggplot2::element_blank(),
      strip.text = ggplot2::element_text(face = "bold")
    )
}







