############################
# E_check_nb_hyperparameter_name.R

# Find the exact NB size / dispersion hyperparameter name
# available inside inlabru::generate()
# to support 0301
##############################

suppressPackageStartupMessages({
  library(inlabru)
  library(dplyr)
})

# 1) Paths of fitted models -------------------

FIT_M1_PATH <- paste0(
  "outputs/models/SWE/5km/2016-2025/",
  "fit_M1_NB_S3T4.rds"
)

FIT_M2_PATH <- paste0(
  "outputs/models/SWE/5km/2016-2025/",
  "fit_M2_NB_S3T4_binary.rds"
)

# 2) read ---------------------
fit_M1 <- readRDS(FIT_M1_PATH)
fit_M2 <- readRDS(FIT_M2_PATH)

# 3) Function for inspecting one model -----------------------

inspect_nb_names <- function(
    fit,
    model_name
) {
  
  cat(
    "\n",
    paste(rep("=", 70), collapse = ""),
    "\nMODEL: ",
    model_name,
    "\n",
    paste(rep("=", 70), collapse = ""),
    "\n",
    sep = ""
  )
  
  bru_name_object <- inlabru::bru_names(fit)
  
  name_table <- data.frame(
    original_name = names(bru_name_object),
    usable_name = unname(bru_name_object),
    stringsAsFactors = FALSE
  )
  
  cat("\nAll names returned by bru_names():\n\n")
  print(
    name_table,
    row.names = FALSE
  )
  
  search_text <- paste(
    name_table$original_name,
    name_table$usable_name
  )
  
  candidates <- name_table |>
    dplyr::filter(
      grepl(
        "size|nbinomial|negative.?binomial|dispersion|overdispersion",
        search_text,
        ignore.case = TRUE
      )
    )
  
  cat("\nPossible NB hyperparameter names:\n\n")
  
  
  if (nrow(candidates) == 0L) {
    cat("No matching name was found in bru_names().\n")
  } else {
    print(
      candidates,
      row.names = FALSE
    )
  }
  
  cat("\nsummary.hyperpar row names:\n\n")
  
  if (is.null(fit$summary.hyperpar)) {
    cat("fit$summary.hyperpar is NULL.\n")
  } else {
    print(
      rownames(fit$summary.hyperpar)
    )
    
    cat("\nFull hyperparameter summary:\n\n")
    print(
      fit$summary.hyperpar
    )
  }
  
  invisible(
    list(
      all_names = name_table,
      candidates = candidates
    )
  )
}

# 4) Inspect both models ---------------------

result_M1 <- inspect_nb_names(
  fit = fit_M1,
  model_name = "M1"
)

result_M2 <- inspect_nb_names(
  fit = fit_M2,
  model_name = "M2"
)

# 5) Compare candidate names between models ------------



cat(
  "\n",
  paste(rep("=", 70), collapse = ""),
  "\nCANDIDATE NAMES SHARED BY BOTH MODELS\n",
  paste(rep("=", 70), collapse = ""),
  "\n",
  sep = ""
)

shared_candidates <- intersect(
  result_M1$candidates$usable_name,
  result_M2$candidates$usable_name
)

if (length(shared_candidates) == 0L) {
  cat("No shared candidate name was found.\n")
} else {
  print(shared_candidates)
}


# 6) Save the inspection results ---------------------------------------

output <- list(
  M1 = result_M1,
  M2 = result_M2,
  shared_candidates = shared_candidates
)

saveRDS(
  output,
  file = "logs/nb_hyperparameter_name_check.rds"
)

cat(
  "\nInspection completed.\n",
  "Results were also saved to: nb_hyperparameter_name_check.rds\n",
  sep = ""
)




