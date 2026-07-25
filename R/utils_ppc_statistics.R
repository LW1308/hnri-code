#########################################
# utils_ppc_statistics.R
#
# Saved for 0303, this is to calculate
# statistics for ppp calculation
#
# mean_y is the mean value of counts
# p_high is the ratio of counts equal to or greater than 2(high_threshold)
#
#########################################

calculate_ppp_statistics <- function(
  yrep_data, #from 0301, replicated data
  model_name,
  observed_col = "observed",
  draw_pattern = "^draw_[0-9]+$",
  high_threshold = 2
){
  # simple check
  if(!observed_col %in% names(yrep_data)){
    stop(
      "Observed column '",
      observed_col,
      "' was not found."
    )
  }
  
  # Identify posterior predictive draw columns
  draw_cols <- grep(
    pattern = draw_pattern,
    x = names(yrep_data),
    value = TRUE
  )
  
  # Another simple check
  if(length(draw_cols) == 0L){
    stop(
      "No posterior predictive draw columns matched: ",
      draw_pattern
    )
  }
  
  observed_values <- yrep_data[[observed_col]]
  
  yrep_matrix <- as.matrix(
    yrep_data[, draw_cols]
  )
  
  storage.mode(yrep_matrix) <- "numeric"

  if (any(!is.finite(observed_values))) {
    stop("Observed counts contain non-finite values.")
  }
  
  if (any(!is.finite(yrep_matrix))) {
    stop("Replicated counts contain non-finite values.")
  }
  
  # Observed statistics -------------------
  
  observed_mean_y <- mean(observed_values)
  
  observed_p_high <- mean(
    observed_values >= high_threshold
  )
  
  # ----------------------------------------------
  # One statistic for each replicated dataset
  # Columns in the matrix correspond to posterior predictive replicates 
  # ----------------------------------------------
  replicated_mean_y <- colMeans(
    yrep_matrix
  )
  
  replicated_p_high <- colMeans(
    yrep_matrix >= high_threshold
  )
  
  
  
  # ppp values' calculation -----------------------------------
  ppp_mean_y <- mean(
    replicated_mean_y >= observed_mean_y
  )
  
  ppp_p_high <- mean(
    replicated_p_high >= observed_p_high
  )
  
  # Compact result table --------------------------------
  ppp_summary <- tibble::tibble(
    model = model_name,
    statistic = c(
      "mean_y",
      "p_high"
    ),
    observed_statistic = c(
      observed_mean_y,
      observed_p_high
    ),
    # maybe also useful
    replicated_mean <- c(
      mean(replicated_mean_y),
      mean(replicated_p_high)
    ),
    ppp = c(
      ppp_mean_y,
      ppp_p_high
    )  
  )
  
  # save the interim result as well, probably useful in the future --------
  replicated_statistics <- dplyr::bind_rows(
    tibble::tibble(
      model = model_name,
      statistic = "mean_y",
      draw_id = draw_cols,
      draw_index = seq_along(draw_cols),
      replicated_statistic = as.numeric(replicated_mean_y),
      observed_statistic = observed_mean_y
    ),
    tibble::tibble(
      model = model_name,
      statistic = "p_high",
      draw_id = draw_cols,
      draw_index = seq_along(draw_cols),
      replicated_statistic = as.numeric(replicated_p_high),
      observed_statistic = observed_p_high
    )
  )
  
  # Save everything --------------
  list(
    summary = ppp_summary,
    replicated_statistics = replicated_statistics
  )
  
}









