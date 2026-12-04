##################################################
# 0303_ppp_calculation_plot.R
# 
# Based on RESET 02 series
#
# mean_y is the mean value of counts
# p_high is the ratio of counts equal to or greater than 2
#
# Bar charts will be plotted and saved.
#
# This is based on 0301 and not very automated. Corrected for submission.
#
####################################################
suppressPackageStartupMessages({
  library(dplyr)
  library(tidyr)
  library(purrr)
  library(ggplot2)
})

source("R/utils_io.R")
source("R/utils_ppc_statistics.R")
# 1) Reading ----------------------------------
TAG_COUNTRY <- "SWE"
TAG_RESOLUTION <- "10km"
TAG_TIME <- "2016-2025"

N_DRAWS <- 100L

output_dir <- file.path(
  "data/processed/model_checks",
  TAG_COUNTRY,
  TAG_RESOLUTION,
  TAG_TIME
)

figure_dir <- file.path(
  "outputs/figures/ppp",
  TAG_COUNTRY,
  TAG_RESOLUTION,
  TAG_TIME
)

dir.create(
  output_dir,
  recursive = TRUE,
  showWarnings = FALSE
)

dir.create(
  figure_dir,
  recursive = TRUE,
  showWarnings = FALSE
)


rep_path <- file.path(
  "data/processed/model_checks",
  TAG_COUNTRY,
  TAG_RESOLUTION,
  TAG_TIME
)

yrep_M1 <- readRDS(
  file.path(
    rep_path,
    paste0(
      "posterior_predictive_replicates_",
      "M1",
      "_",
      N_DRAWS,
      "_draws.rds"
    )
  )
)
yrep_M2 <- readRDS(
  file.path(
    rep_path,
    paste0(
      "posterior_predictive_replicates_",
      "M2",
      "_",
      N_DRAWS,
      "_draws.rds"
    )
  )
)


# 2) Calculate ppp for M1 and M2 separately --------------------------
# packed in utils_ppc_statistics.R

ppp_M1 <- calculate_ppp_statistics(
  yrep_data = yrep_M1,
  model_name = "M1",
  high_threshold = 2 #This is to say the threshold of p_high is 2 
)

ppp_M2 <- calculate_ppp_statistics(
  yrep_data = yrep_M2,
  model_name = "M2",
  high_threshold = 2
)
#ppp_M1$summary

# 3) Pack up and combine results together -------------------
ppp_summary <- bind_rows(
  ppp_M1$summary,
  ppp_M2$summary
)

# interim, maybe useful
ppp_replicated_statistics <- bind_rows(
  ppp_M1$replicated_statistics,
  ppp_M2$replicated_statistics
)


# setting sequence and lables 
ppp_summary <- ppp_summary |>
  mutate(
    model = factor(
      model,
      levels = c("M1", "M2")
    ),
    statistic = factor(
      statistic,
      levels = c("mean_y", "p_high"),
      labels = c(
        "Mean count",
        "Proportion of counts >= 2"
      )
    )
  )

# 4) Plot bar charts -----------------------------------------------
# Types of statistics are expanded on the x-axis.
# posterior predictive p-values are on the y-axis.
# M1 and M2 are two bars under each name of statistics.

p_ppp <- ggplot(
  ppp_summary,
  aes(
    x = statistic,
    y = ppp,
    fill = model
  )
) +
  geom_col(
    position = position_dodge(
      width = 0.75
    ),
    width = 0.65
  ) +
  
  # Numerical values above bars
  geom_text(
    aes(
      label = sprintf("%.3f", ppp)
    ),
    position = position_dodge(
      width = 0.75
    ),
    vjust = -0.4,
    size = 4
  ) +
  
  # Reference value
  geom_hline(
    yintercept = 0.5,
    linetype = "dashed",
    linewidth = 0.8,
    colour = "grey40"
  ) +
  
  ggplot2::scale_y_continuous(
    limits = c(0, 1.06),
    breaks = seq(
      from = 0,
      to = 1,
      by = 0.2
    ),
    expand = ggplot2::expansion(
      mult = c(0, 0)
    )
  ) +
  
  ggplot2::labs(
    #title = "Posterior predictive p-values",
    title = NULL,
    #subtitle = paste0(
    #  "PPP: proportion of replicated statistics ",
    #  "greater than or equal to the observed statistic"
    #),
    subtitle = NULL,
    x = "Test statistic",
    y = "PPP",
    fill = "Model",
    #caption = "The dashed horizontal line marks PPP = 0.5."
    caption = NULL
    ) +
  
  ggplot2::theme_minimal(
    base_size = 14
  ) +
  
  ggplot2::theme(
    panel.grid.minor = ggplot2::element_blank(),
    panel.grid.major.x = ggplot2::element_blank(),
    plot.title = ggplot2::element_text(
      face = "bold",
      hjust = 0.5
    ),
    plot.subtitle = ggplot2::element_text(
      hjust = 0.5
    ),
    plot.title.position = "plot",
    legend.position = "bottom"
  )

p_ppp

# 5) Save the results ----------------------------------------

saveRDS(
  ppp_summary,
  file = file.path(
    output_dir,
    paste0(
      "posterior_predictive_p_values_",
      N_DRAWS,
      "_draws.rds"
    )
  )
)


saveRDS(
 ppp_replicated_statistics,
 file = file.path(
   output_dir,
   paste0(
     "posterior_predictive_statistics_",
     N_DRAWS,
     "_draws.rds"
   )
 )
)

ggsave(
  filename = file.path(
    figure_dir,
    paste0(
      "posterior_predictive_p_values_",
      N_DRAWS,
      "_draws_submission.png"
    )
  ),
  plot = p_ppp,
  width = 8,
  height = 6,
  dpi = 300
)

