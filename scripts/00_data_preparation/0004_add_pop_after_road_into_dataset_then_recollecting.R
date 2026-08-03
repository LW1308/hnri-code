#######################################################################
# 0004_add_pop_after_road_into_dataset_then_recollecting.R
# Worldpop will be added from 2016-2025
# And then the sequence of everything 
# will be slighted adjusted (lake data and sth else will be dropped)
# then everything will be saved
########################################################################

# 1) Loading necessary stuff ---------------------------
library(sf)
library(dplyr)
library(tidyr)
library(terra)
library(exactextractr)

sf::sf_use_s2(FALSE)

TAG_COUNTRY <- "SWE"
TAG_RESOLUTION <- "10km"
TAG_TIME <- "2016-2025"

grid_path <- file.path("data/processed/grid_and_counts", TAG_COUNTRY, TAG_RESOLUTION, TAG_TIME)

grid_use <- st_read(file.path(grid_path, paste0("grid_valid_no_lakes_",TAG_COUNTRY,"_",TAG_RESOLUTION,"_EPSG3006.gpkg")))
model_df <- readRDS(paste0(grid_path, "/model_df_road_grid_counts_no_lakes_", TAG_COUNTRY,"_", TAG_RESOLUTION, "_",TAG_TIME, ".rds"))

# population data

years <- 2016:2025

pop_list <- setNames(
  lapply(years, function(y) {
    rast(sprintf("data/raw/pop_data/SWE/swe_pop_%d_CN_100m_R2025A_v1.tif", y))
  }),
  years
)

# 2) Pop rast extract and summary(sum) -------------------------------

# Let the grid become CRS of pop, then exact extract
grid_for_pop <- st_transform(grid_use, crs(pop_list[[1]]))

extract_pop_sum <- function(pop_rast, grid_poly, year){
  v <- exact_extract(pop_rast, grid_poly, "sum")
  tibble(
    grid_id = grid_for_pop$grid_id, # use the grid_id sequence as the original grid_keep
    year = as.integer(year),
    pop_sum = as.numeric(v)
  )
}

# all years, one long table, this might take time since it needs memory
grid_pop_year <- bind_rows(lapply(names(pop_list), function(yy) {
  extract_pop_sum(pop_list[[yy]], grid_for_pop, yy)
}))

grid_for_pop <- grid_for_pop |>
  st_drop_geometry() |>
  select(grid_id, A_valid_km2)

grid_pop_year <- grid_pop_year |>
  left_join(grid_for_pop, by = "grid_id") |>
  mutate(
    pop_density = ifelse(A_valid_km2 > 0, pop_sum / A_valid_km2, NA_real_)
  )

grid_pop_year <- grid_pop_year |>
  st_drop_geometry() |>
  select(grid_id,pop_sum,pop_density,year)

saveRDS(grid_pop_year, paste0("data/interim/grid_pop_year_",TAG_COUNTRY,"_",TAG_RESOLUTION,"_",TAG_TIME,".rds"))

# 3) Add grid_pop_year into model_df ---------------------------------

# one quick comment is that grid_use should only contains info of grid itself
# like the instrinct attributions of girds, not the things happen or exist 
# In contrast, model_df should have the info needed to fit the model
# which can include response variable, pop, road, etc. together with id of grids

model_df2 <- model_df |>
  left_join(grid_pop_year, by = c("grid_id", "year"))

# 4) Re-collecting and saving ---------------------------------

# A_land_including_lakes_km2, lake_km2, lake_ratio are dropped here because 
# They are not included in the modelling, and densities are all based on
# the land admin area without lake ("valid area")
# therefore, there is no reason to keep the lake related columns above

# iT IS ALSO 
model_df2 <- model_df2 [c("grid_id", "year", "A_valid_km2", "n_events", "n_log", "pop_sum", "pop_density", "road_km",
         "road_density")]

saveRDS(model_df2, file.path("data/processed/grid_and_counts/", TAG_COUNTRY, TAG_RESOLUTION, TAG_TIME, "model_df_pop_and_road.rds"))

message("Pop data is involved and saved into new model_df, the sequence has been rearranged.")









