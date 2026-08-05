#############################################
# utils_nbinomial_pearson.R
#
# Functions for posterior draw-wise 
# Pearson residuals
#
# under family = "nbinomial"
#
#
###############################################

# 1) Conditional moments of the NB model -------------------------------

nb_moments <- function(
    eta_nb,
    size_nb
) {
  
  eta_nb <- as.numeric(eta_nb)
  size_nb <- as.numeric(size_nb)
  
  n <- length(eta_nb)
  
  if (n == 0L) {
    stop("eta_nb must contain at least one value.")
  }
  
  if (!length(size_nb) %in% c(1L, n)) {
    stop(
      "size_nb must have length 1 or length(eta_nb)."
    )
  }
  
  size_nb <- rep_len(
    size_nb,
    n
  )
  
  if (any(!is.finite(eta_nb))) {
    stop("eta_nb contains non-finite values.")
  }
  
  if (any(!is.finite(size_nb)) ||
      any(size_nb <= 0)) {
    stop(
      "size_nb must contain finite positive values."
    )
  }
  
  mean_y <- exp(eta_nb)
  
  var_y <-
    mean_y +
    mean_y^2 / size_nb # formula of NB
  
  data.frame(
    eta_nb = eta_nb,
    size_nb = size_nb,
    mean_y = mean_y,
    var_y = var_y
  )
}

# 2) Add draw-wise Pearson residuals ---------------------------------

add_pearson_residual <- function(
  moment_df,
  observed
){
  observed <- as.numeric(observed)
  
  if (length(observed) != nrow(moment_df)) {
    stop(
      "length(observed) must equal nrow(moment_df)."
    )
  }
  
  if (any(!is.finite(observed)) ||
      any(observed < 0)) {
    stop(
      "observed must contain finite non-negative values."
    )
  }
  
  if (any(!is.finite(moment_df$var_y)) ||
      any(moment_df$var_y <= 0)) {
    stop(
      "All conditional variances must be finite and positive."
    )
  }
  
  moment_df$observed <- observed
  
  moment_df$pearson_residual <-
    (
      observed -
        moment_df$mean_y
    ) /
    sqrt(moment_df$var_y)
  
  moment_df
  
}

# 3) Process one posterior draw --------------------------------------
process_one_nb_sample <- function(
    sample_df,
    sample_id,
    evaluation_data,
    response_col = "n_events",
    unit_id_col = "unit_id",
    grid_id_col = "grid_id",
    year_col = "year"
) {
  
  required_sample_columns <- c(
    "eta_nb",
    "size_nb"
  )
  
  missing_sample_columns <- setdiff(
    required_sample_columns,
    names(sample_df)
  )
  
  if (length(missing_sample_columns) > 0L) {
    stop(
      "Generated sample is missing: ",
      paste(
        missing_sample_columns,
        collapse = ", "
      )
    )
  }
  
  if (nrow(sample_df) !=
      nrow(evaluation_data)) {
    stop(
      "Generated sample has ",
      nrow(sample_df),
      " rows, whereas evaluation_data has ",
      nrow(evaluation_data),
      " rows."
    )
  }
  
  moments <- nb_moments(
    eta_nb = sample_df$eta_nb,
    size_nb = sample_df$size_nb
  )
  
  moments <- add_pearson_residual(
    moment_df = moments,
    observed = evaluation_data[[response_col]]
  )
  
  moments |>
    tibble::as_tibble() |>
    dplyr::mutate(
      sample_id = sample_id,
      unit_id = evaluation_data[[unit_id_col]],
      grid_id = evaluation_data[[grid_id_col]],
      year = evaluation_data[[year_col]],
      .before = 1
    )
}

# 4) Summarise residual posterior by unit --------------------------------

summarise_pearson_draws <- function(
    draws_long,
    unit_id_col = "unit_id"
) {
  
  required_columns <- c(
    unit_id_col,
    "sample_id",
    "mean_y",
    "var_y",
    "pearson_residual"
  )
  
  missing_columns <- setdiff(
    required_columns,
    names(draws_long)
  )
  
  if (length(missing_columns) > 0L) {
    stop(
      "Missing columns: ",
      paste(
        missing_columns,
        collapse = ", "
      )
    )
  }
  
  draws_long |>
    dplyr::group_by(
      .data[[unit_id_col]]
    ) |>
    dplyr::summarise(
      mean_y_post =
        mean(
          .data$mean_y
        ),
      
      mean_conditional_var =
        mean(
          .data$var_y
        ),
      
      pearson_mean =
        mean(
          .data$pearson_residual
        ),
      
      pearson_median =
        stats::median(
          .data$pearson_residual
        ),
      
      pearson_sd =
        stats::sd(
          .data$pearson_residual
        ),
      
      pearson_q025 =
        stats::quantile(
          .data$pearson_residual,
          probs = 0.025,
          names = FALSE
        ),
      
      pearson_q975 =
        stats::quantile(
          .data$pearson_residual,
          probs = 0.975,
          names = FALSE
        ),
      
      prob_residual_positive =
        mean(
          .data$pearson_residual > 0
        ),
      
      prob_abs_residual_gt_2 =
        mean(
          abs(
            .data$pearson_residual
          ) > 2
        ),
      
      .groups = "drop"
    )
}




