######################################################
# 0302_discrepancy.R
##
# RESET FOR MAPPING (spatial_id), based on reset fitted model
#
# This is to generate the discrepancy between replicated 0 ratio
# and observed 0 ratio across all observation units
#
# This is based on the result (drawn replicated datasets) of 0301
# 
# The plot is made and saved.
#
# This is not very automated. Converted for submission
######################################################

suppressPackageStartupMessages({
  library(dplyr)
  library(tidyr)
  library(purrr)
  library(ggplot2)
})

source("R/utils_io.R")

# 1) Reading ----------------------------------
TAG_COUNTRY <- "SWE"
TAG_RESOLUTION <- "10km"
TAG_TIME <- "2016-2025"

N_DRAWS <- 100L
ECDF_CUTOFF <- 20L

output_dir <- file.path(
  "data/processed/model_checks",
  TAG_COUNTRY,
  TAG_RESOLUTION,
  TAG_TIME
)

figure_dir <- file.path(
  "outputs/figures/discrepancy",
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


# 2) Identify posterior predictive draw columns -----------------

draw_cols <- grep(
  pattern = "^draw_[0-9]+$",
  x = names(yrep_M1),
  value = TRUE
)

# 3) Calculate the zero proportion of the observation -----------------------
observed_zero_prop <- mean(
  yrep_M1$observed == 0
)


# 4) Zero proportions of the simulated data --------------------------------
# This part can be further automated in the future
yrep_M1_used <- yrep_M1[, draw_cols]
yrep_M2_used <- yrep_M2[, draw_cols]


simulated_zero_prop_M1 <- colMeans(
  yrep_M1_used == 0
)

simulated_zero_prop_M2 <- colMeans(
  yrep_M2_used == 0
)

#summary(simulated_zero_prop_M2)


# 5) Calculate discrepancy -------------------------------------------------
discrepancy_M1 <- simulated_zero_prop_M1 - observed_zero_prop
discrepancy_M2 <- simulated_zero_prop_M2 - observed_zero_prop

discrepancy_df <- bind_rows(
  tibble(
    model = "M1",
    draw_id = seq_along(discrepancy_M1),
    discrepancy = discrepancy_M1
  ),
  tibble(
    model = "M2",
    draw_id = seq_along(discrepancy_M2),
    discrepancy = discrepancy_M2
  )
) |>
  mutate(
    model = factor( # turn model names into categories as factors
      model,
      levels = c("M2", "M1") # M2 first(below), M1 stacks on it
    )
)


# 6) Summarize discrepancy ------------------------------------
discrepancy_summary <- discrepancy_df |>
  group_by(model) |>
  dplyr::summarise(
    mean_discrepancy = mean(discrepancy),
    lower_95 = quantile(
      discrepancy,
      probs = 0.025,
      names = FALSE
    ),
    upper_95 = quantile(
      discrepancy,
      probs = 0.975,
      names = FALSE
    )
  )

# 7) Plot discrepancy -------------------------------------

p_discrepancy <- ggplot(
  discrepancy_df,
  aes(
    x = discrepancy,
    y = model
  )
) +
  # Ref line: discrepancy = 0
  geom_vline(
    aes(
    xintercept = 0,
    colour = "Zero discrepancy",
    linetype = "Zero discrepancy"
    ),
    linewidth = 1.2,
    key_glyph = "path",
    show.legend = c(
      colour = FALSE,
      linetype = TRUE
    )
  ) + 
  
  # 100 posterior predictive discrepancies
  geom_point(
    aes(
    colour = "Replicated discrepancies",
    shape = "Replicated discrepancies"
    ),
    alpha = 0.55,
    size = 2,
    position = position_jitter(
      width = 0,
      height = 0.03,
      seed = 20260725
    ),
    show.legend = c(
      colour = FALSE,
      shape = TRUE
    )
  ) +
  
  # 95% posterior predictive interval
  geom_segment(
    data = discrepancy_summary,
    aes(
      x = lower_95,
      xend = upper_95,
      y = model,
      yend = model,
      colour = "95% interval",
      linetype = "95% interval"
      ),
    linewidth = 1.4,
    inherit.aes = FALSE,
    show.legend = c(
      colour = FALSE,
      linetype = TRUE
    ),
    key_glyph = "path"
  ) +
  

  # Mean discrepancy
  geom_point(
    data = discrepancy_summary,
    aes(
      x = mean_discrepancy,
      y = model,
      colour = "Mean discrepancy",
      shape = "Mean discrepancy"
      ),
    inherit.aes = FALSE,
    size = 4,
    show.legend = c(
      colour = FALSE,
      shape = TRUE
    )
  ) + 
  
  theme_minimal(
    base_size = 14
  ) + 
  theme(
    panel.grid.minor = ggplot2::element_blank(),
    panel.grid.major.y = ggplot2::element_blank(),
    
    # Keep and format the y-axis title
    axis.title.y = ggplot2::element_text(
      face = "bold",
      margin = ggplot2::margin(r = 10)
    ),
    
    axis.title.x = ggplot2::element_text(
      margin = ggplot2::margin(t = 10)
    ),
    
    # Centre the title
    plot.title = ggplot2::element_text(
      face = "bold",
      hjust = 0.5
    ),
    
    # Centre relative to the whole plot rather than only the panel
    plot.title.position = "plot",
    
    legend.position = "bottom",
    legend.justification = "center"
  ) + 
  labs(
    title = "Posterior predictive discrepancy in zero proportions",
    y = "Model",
    x = expression(Delta[0] == T(y^rep) - T(y))
  ) + 
  scale_color_manual(
    values = c(
      "Replicated discrepancies" = "darkturquoise",
      "Mean discrepancy" = "darkorange",
      "95% interval" = "orange",
      "Zero discrepancy" = "firebrick"
    ),
    guide = "none"
  ) +
  
  scale_shape_manual(
    name = NULL,
    values = c(
      "Replicated discrepancies" = 16,
      "Mean discrepancy" = 18
    ),
    breaks = c(
      "Replicated discrepancies",
      "Mean discrepancy"
    )
  ) +
  
  scale_linetype_manual(
    name = NULL,
    values = c(
      "95% interval" = "solid",
      "Zero discrepancy" = "dashed"
    ),
    breaks = c(
      "95% interval",
      "Zero discrepancy"
    )
  ) +
  
  # specify the shape of legend
  guides(
    shape = guide_legend(
      order = 1,
      override.aes = list(
        colour = c(
          "darkturquoise",
          "darkorange"
        ),
        size = c(2.5, 4),
        alpha = c(0.8, 1)
      )
    ),
    
    linetype = guide_legend(
      order = 2,
      override.aes = list(
        colour = c(
          "orange",
          "firebrick"
        ),
        linewidth = c(1.4, 1.2)
      )
    )
  )
    
p_discrepancy <- p_discrepancy + 
  labs(
    title = NULL,
    subtitle = NULL,
    caption = NULL
  )



# 8) Save results ----------------------------------------------------

saveRDS(
  discrepancy_df,
  file = file.path(
    output_dir,
    paste0(
      "posterior_predictive_zero_discrepancy_",
      N_DRAWS,
      "_draws.rds"
    )
  )
)

saveRDS(
  discrepancy_summary,
  file = file.path(
    output_dir,
    paste0(
      "posterior_predictive_zero_discrepancy_summary_",
      N_DRAWS,
      "_draws.rds"
    )
  )
)

ggplot2::ggsave(
  filename = file.path(
    figure_dir,
    paste0(
      "posterior_predictive_zero_proportion_discrepancy_",
      N_DRAWS,
      "_draws_submission.png"
    )
  ),
  plot = p_discrepancy,
  width = 10,
  height = 5,
  dpi = 300
)




