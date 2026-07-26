#######################################################
# utils_0nbinomial_pearson.R
# 
# Functions packed up for POSTERIOR DRAW-WISE PEARSON RESIDUAL
#
# Some raw joint posterior outputs
#   Sets of joint posterior draws of (hyper)parameters
#   (param needed in linear terms)
#   hyperparameters for 0-inflated probability
#   NB size hyperparameters
#
# Derivative Values at each unit per draw
#   0-inflate probability 
#   NB component conditional mean
#   0nbinomial(total) conditional mean
#   0nbinomial(variance) conditional variance
#
# Then form up the target
#   Posterior draw-wise pearson residual r_{s,t}^{(b)}
# 
# This script is to collect the calculation of values above.
# Under family = "0nbinomial", variant = 0 (in my study this does not 
# really matter since 'exposure' is always one, it should eventually
# make no difference)
#######################################################
# 1) Conditional moments of the zero-inflated NB model (0nbinomial conditional mean) -----------------------
# together with the related values in order to obtain these moments
zinb_moments <- function(
  eta_nb,
  eta_zero, 
  size_nb
){
  eta_nb <- as.numeric(eta_nb)
  eta_zero <- as.numeric(eta_zero)
  size_nb <- as.numeric(size_nb)
  
  n <- length(eta_nb)
  
  if (!length(eta_zero) %in% c(1L, n)) {
    stop("eta_zero must have length 1 or length(eta_nb).")
  }
  
  if (!length(size_nb) %in% c(1L, n)) {
    stop("size_nb must have length 1 or length(eta_nb).")
  }
  
  # making them have the same length, then mu can be calculated through all units in each draw
  eta_zero <- rep_len(eta_zero, n)
  size_nb <- rep_len(size_nb, n)
  
  
  if (any(!is.finite(eta_nb))) {
    stop("eta_nb contains non-finite values.")
  }
  
  if (any(!is.finite(eta_zero))) {
    stop("eta_zero contains non-finite values.")
  }
  
  if (any(!is.finite(size_nb)) || any(size_nb <= 0)) {
    stop("size_nb must contain finite positive values.")
  }
  
  # Structural-zero probability
  prob_structural_zero <- plogis(eta_zero)
  
  # Negative binomial component conditional mean m
  # Offset is already inside eta_nb in the model design
  mean_nb <- exp(eta_nb)
  
  # Negative-binomial component variance Var(N_{s,t}|\Theta)
  var_nb <- mean_nb + mean_nb^2 / size_nb
  
  # (Overall) 0nbinomial conditional mean
  mean_y <- (1 - prob_structural_zero) * mean_nb
  
  # (Overall) 0nbinomial conditional variance
  var_y <- (1 - prob_structural_zero) * var_nb +
    prob_structural_zero * (1 - prob_structural_zero) * mean_nb^2
  
  # Together pack and return
  data.frame(
    eta_nb = eta_nb, # raw
    eta_zero = eta_zero, # raw
    prob_structural_zero = prob_structural_zero,
    mean_nb = mean_nb,
    size_nb = size_nb, # raw
    var_nb = var_nb,
    mean_y = mean_y,
    var_y = var_y
  )
}


# 2) Add draw-wise Pearson residuals -----------------------------------------
# make use of results of 1)
# also here observed is also added
add_pearson_residual <- function(
    moment_df,
    observed
) {
  observed <- as.numeric(observed)
  
  if (length(observed) != nrow(moment_df)){
    stop(
    "length(observed) must equal to nrow(moment_df)."
    )
  }
  
  if (any(!is.finite(moment_df$var_y)) || any(moment_df$var_y <= 0)){
    stop("All conditonal variances of Y must be finite and positive.")
  }
  
  moment_df$observed <- observed
  
  moment_df$pearson_residual <- (observed - moment_df$mean_y) / sqrt(moment_df$var_y)
  
  moment_df
}




# 3) Summarize residual posterior for each unit -------------------------------
# if moment_df of all draws have been obtained
# some summaries can be obtained for posterior draw wise Pearson residuals
summarise_pearson_draws <- function(
  draws_long,
  unit_id_col = "unit_id"
) {
  required <- c(
    unit_id_col,
    "sample_id",
    "mean_y",
    "var_y",
    "pearson_residual"
  )
  
  missing <- setdiff(required, names(draws_long))
  
  if (length(missing) > 0L){
    stop(
      "Missing columns: ",
      paste(missing, collapse = ", ")
    )
  }
  
  draws_long |>
    dplyr::group_by(.data[[unit_id_col]]) |>
    dplyr::summarise(
      mean_y_post = mean(.data$mean_y),
      
      mean_conditional_var = mean(.data$var_y),
      
      pearson_mean = mean(.data$pearson_residual),
      
      pearson_median = median(.data$pearson_residual),
      
      pearson_sd = sd(.data$pearson_residual),
      
      pearson_q025 = quantile(
        .data$pearson_residual,
        probs = 0.025,
        names = FALSE
      ),

    
      pearson_q975 = quantile(
        .data$pearson_residual,
        probs = 0.975,
        names = FALSE
      ),
      
      prob_residual_positive = mean(.data$pearson_residual > 0),

      prob_abs_residual_gt_2 = 
        mean(abs(.data$pearson_residual) > 2),
    
      .groups = "drop"
      )

}



