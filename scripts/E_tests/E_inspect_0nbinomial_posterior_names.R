#######################################
# E_inspect_0nbinomial_posterior_names.R
# 
# Through this 
# size_for_0nbinomial_observations
# beta0_for_0nbinomial_observations
# beta1_for_0nbinomial_observations
#######################################

library(inlabru)
library(INLA)

MODEL_PATH <- "outputs/models/SWE/5km/2016-2025/fit_M2_ZINB_S3T2_binary.rds"

fit_M2 <- readRDS(MODEL_PATH)

# Names known to inlabru
print(inlabru::bru_names(fit_M2))

# Likelihood hyperparameter summaries
print(fit_M2$summary.hyperpar)

# A raw posterior sample without a prediction expression.
# According to generate() documentation, formula = NULL
# returns latent and hyperparameter states as named elements.

probe_raw <- inlabru::generate(
  fit_M2,
  formula = NULL,
  n.samples = 2L,
  seed = 20260726L
)

str(probe_raw, max.level = 3)

saveRDS(
  probe_raw,
  "outputs/tables/diagnostics_names_0nbinomial_generate_raw.rds"
)






