###########################################
# 0402_descriptive_count_and_area.R
# 
# To generate a descriptive table for data under scales of 5km, 10km and 20km.
# Y_{s,t}: scale, #entry, 0-proportion, Q1(0.25 quantile), median, Q3(0.75 quantile), max, mean(non-zeros), sd(non-zeros)
# A_s: scale, min, mean, sd
#
# NEW: non-zero Q1 median Q3 of Y_{s,t}
# here in the script, 5,10,20km need running first.
#
###########################################
library(dplyr)
source("R/utils_descriptive_summary.R")

TAG_COUNTRY <- "SWE"
TAG_RESOLUTION1 <- "5km"
TAG_RESOLUTION2 <- "10km"
TAG_RESOLUTION3 <- "20km"
TAG_TIME <- "2016-2025"

grid_path1 <- file.path("data/processed/grid_and_counts", TAG_COUNTRY, TAG_RESOLUTION1, TAG_TIME)
grid_path2 <- file.path("data/processed/grid_and_counts", TAG_COUNTRY, TAG_RESOLUTION2, TAG_TIME)
grid_path3 <- file.path("data/processed/grid_and_counts", TAG_COUNTRY, TAG_RESOLUTION3, TAG_TIME)

model_df1 <- readRDS(paste0(grid_path1, "/model_df_initial_", TAG_COUNTRY, "_", TAG_RESOLUTION1, "_", TAG_TIME, ".rds"))
model_df2 <- readRDS(paste0(grid_path2, "/model_df_initial_", TAG_COUNTRY, "_", TAG_RESOLUTION2, "_", TAG_TIME, ".rds"))
model_df3 <- readRDS(paste0(grid_path3, "/model_df_initial_", TAG_COUNTRY, "_", TAG_RESOLUTION3, "_", TAG_TIME, ".rds"))

#grid1 <- readRDS(file.path(grid_path1,"grid_with_spatial_id.rds"))
#grid2 <- readRDS(file.path(grid_path2,"grid_with_spatial_id.rds"))
#grid3 <- readRDS(file.path(grid_path3,"grid_with_spatial_id.rds"))

# Summarizing -------------------------------------------------
summary_5km <- make_descriptive_summary(
  df = model_df1,
  resolution_label = TAG_RESOLUTION1,
  count_col = "n_events",
  grid_id_col = "grid_id",
  area_col = "A_valid_km2"
)

summary_10km <- make_descriptive_summary(
  df = model_df2,
  resolution_label = TAG_RESOLUTION2,
  count_col = "n_events",
  grid_id_col = "grid_id",
  area_col = "A_valid_km2"
)

summary_20km <- make_descriptive_summary(
  df = model_df3,
  resolution_label = TAG_RESOLUTION3,
  count_col = "n_events",
  grid_id_col = "grid_id",
  area_col = "A_valid_km2"
)

summary_all <- bind_rows(
  summary_5km,
  summary_10km,
  summary_20km
)

# Saving ----------------------------------
save_path0 <- file.path("data/processed/grid_and_counts", paste0(TAG_RESOLUTION1,"+",TAG_RESOLUTION2,"+",TAG_RESOLUTION3))

dir.create(save_path0, showWarnings = FALSE, recursive = TRUE)

save_path  <- file.path(save_path0, "descriptive_summary.rds")
excel_path <- file.path(save_path0, "descriptive_summary.csv")
saveRDS(summary_all, save_path)
write.csv(summary_all, excel_path, row.names = FALSE)

message("---------------------0402 completed---------------------")
message(paste0("data saved in: ", save_path))







