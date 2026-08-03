####################################################
# 0006_interaction_and_super_reporters.R
# 
# This is to get the interaction term
# and the super_reporters term
# After these operations they should be saved
# into the output model_df file
# in the 0005
#
#####################################################
# 1) package loading and necessary tags -------------------------------
library(readr)
library(dplyr)
library(sf)
library(tidyr)

sf::sf_use_s2(FALSE)

TAG_COUNTRY <- "SWE"
TAG_RESOLUTION <- "10km"
TAG_TIME <- "2016-2025"


# 2) Loading for superuser effect calculation ----------------------------------
# manually
YEAR_MIN <- 2016
YEAR_MAX <- 2025
BAD_PROTOCOL <- c("P20", "P60", "P62")

events_clean <- read.csv(file.path("data/processed/grid_and_counts/", TAG_COUNTRY, 
                                 TAG_RESOLUTION, TAG_TIME, paste0("events_table_valid_no_lakes_",TAG_COUNTRY,"_",TAG_TIME,".csv"))) |>
  select(
    LONGITUDE,
    LATITUDE,
    grid_id,
    OBSERVATION_DATE,
    PROTOCOL_CODE,
    OBSERVER_ID
  ) |>
  mutate(
    LONGITUDE = as.numeric(gsub(",", ".", LONGITUDE)),
    LATITUDE = as.numeric(gsub(",", ".", LATITUDE)),
    obs_date = as.Date(OBSERVATION_DATE),
    year = as.integer(format(obs_date, "%Y"))
  ) |>
  filter(!is.na(LONGITUDE)) |>
  filter(!is.na(LATITUDE)) |>
  filter(!is.na(obs_date)) |>
  filter(year >= YEAR_MIN, year <= YEAR_MAX) |>
  filter(!(PROTOCOL_CODE %in% BAD_PROTOCOL))

# taking a peek manually here is possible
events_clean <- events_clean |>
  select(
    grid_id,
    OBSERVER_ID,
    year
  )
# only useful for superuser


# 3) Superuser effect calculation ----------------------------------------

entropy_result <- events_clean |>
  group_by(grid_id, year, OBSERVER_ID) |>
  summarise(n = n(), .groups = "drop") |>
  group_by(grid_id, year) |>
  mutate(
    total_events = sum(n),
    p = n / total_events
  ) |>
  summarise(
    shannon_entropy = -sum(p * log2(p)),
    max_shannon_entropy = log2(first(total_events)),
    super_reporters = max_shannon_entropy - shannon_entropy,
    n_observers = n_distinct(OBSERVER_ID),
    .groups = "drop"
  )


# 4) Combination with model_df ---------------------------------------------
grid_path <- file.path("data/processed/grid_and_counts", TAG_COUNTRY, TAG_RESOLUTION, TAG_TIME)

model_df <- readRDS(file.path(grid_path, paste0("model_df_with_n2k_pop_road",TAG_COUNTRY,"_",TAG_RESOLUTION,"_",TAG_TIME,".rds")))

model_df2 <- model_df |>
  left_join(entropy_result, by = c("grid_id", "year")) |>
  mutate(
    across(
      c(
        n_observers,
        shannon_entropy,
        max_shannon_entropy,
        super_reporters
      ),
      ~ replace_na(.x, 0)
    )
  )

# 5) Interaction term creation ----------------------------------------

# the z-score of log1p of pop and road density
# then take the product of these two

model_df2 <- model_df2 |>
  mutate(
    int_pop_road = as.numeric(scale(log1p(pop_density))) * 
      as.numeric(scale(log1p(road_density)))
  )

# 6) Saving --------------------------------------
# Till this point, all covariates in the research range 
# now are ready to go.
saveRDS(
  model_df2,
  paste0(grid_path,"/model_df_initial_", TAG_COUNTRY, "_", TAG_RESOLUTION, "_", TAG_TIME, ".rds")
)

message("The data preparation is completed.")
message("The next step is to make sure the combination of spatial and temporal effects.")












































