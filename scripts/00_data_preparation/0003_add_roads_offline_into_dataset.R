# ============================================
# 0003_add_roads_offline_into_dataset.R
# Offline OSM roads from sweden-latest.osm.pbf
# This is to make the dataset needed for model fitting
# It will be combined with the grid_count data
# The road data is not updated with time, it is based
# on OSM set in 20260304
# A NEW SYSTEM LIKE 0004 TO USE TAGS TO FIX THE DIRECTORY ISSUE
# ============================================

library(sf)
library(dplyr)

sf::sf_use_s2(FALSE)

# ---- Paths -----
TAG_COUNTRY <- "SWE"
TAG_RESOLUTION <- "10km" #5km, 10km, 20km, corresponding to 0002.
TAG_TIME <- "2016-2025"

art_dir <- file.path("data/processed/grid_and_counts", TAG_COUNTRY, TAG_RESOLUTION, TAG_TIME)

#art_dir <- "data/processed/grid_and_counts/SWE/5km/2016-2025"
pbf_path <- "data/raw/road_data/sweden-260304.osm.pbf"

# ---- Load existing artifacts -----

grid_keep <- readRDS(file.path(art_dir, paste0("grid_valid_no_lakes_SWE_",TAG_RESOLUTION, "_EPSG3006.rds")))
# model_df is, together with model_df2, in the future, the combination of grid info and all variables 
model_df  <- read.csv(file.path(art_dir, paste0("grid_counts_valid_no_lakes_SWE_", TAG_RESOLUTION,"_2016-2025.csv")))

# ---------------- Read roads from PBF (offline) --------------
library(osmextract)

highway_keep <- c(
  "motorway","trunk","primary","secondary","tertiary",
  "residential","unclassified","service","living_street"
)

# read lines
roads_wgs <- oe_read(
  pbf_path,
  layer = "lines"
)

roads_wgs <- roads_wgs |>
  filter(!is.na(highway), highway %in% highway_keep) |>
  select(osm_id, highway, geometry)

# ---- 2) Project to EPSG:3006 and crop to grid bbox ---------
roads_3006 <- st_transform(roads_wgs, st_crs(grid_keep))
roads_3006 <- st_crop(roads_3006, st_bbox(grid_keep))
roads_3006 <- st_make_valid(roads_3006)
roads_3006 <- roads_3006 |> distinct(osm_id, .keep_all = TRUE)

# save the road here, do not have to read pbf again
dir.create("data/processed/osm_offline", recursive = TRUE, showWarnings = FALSE)
st_write(roads_3006, paste0("data/processed/osm_offline/roads_", TAG_COUNTRY, "_",TAG_RESOLUTION,"_fromPBF_EPSG3006.gpkg"), delete_dsn = TRUE)

# ---- 3) Road -> grid length ------------------------------
# poly intersect line -> section in each grid
roads_in_grid <- st_intersection(
  grid_keep |> select(grid_id),
  roads_3006 |> select(osm_id, highway)
)# road in pieces in grids, takes time

roads_in_grid <- sf::st_collection_extract(roads_in_grid, "LINESTRING", warn = FALSE)
# also takes time, lines only, better in distance calculating

#calculate the length in each grid
roads_in_grid$len_km <- as.numeric(st_length(roads_in_grid)) / 1000

road_len <- roads_in_grid |> 
  st_drop_geometry() |>
  group_by(grid_id) |>
  summarise(road_km = sum(len_km, na.rm = TRUE), .groups = "drop")

# ----- 4) Compute road_density and join to model_df ---------------------------
grid_area <- grid_keep |>
  st_drop_geometry() |>
  select(grid_id, A_valid_km2)

grid_road <- grid_area |> 
  left_join(road_len, by = "grid_id")|>
  mutate(
    road_km = ifelse(is.na(road_km), 0, road_km),
    road_density = ifelse(A_valid_km2 > 0, road_km / A_valid_km2, NA_real_)
  ) |>
  select(grid_id, road_km, road_density)

model_df2 <- model_df |> 
  left_join(grid_road, by = "grid_id")


# ---------------------------- 5) Save outputs --------------------------------
# Not really used grid_road;
#saveRDS(grid_road, file.path(art_dir, "grid_road_SWE_5km_fromPBF.rds"))
#write.csv(grid_road, file.path(art_dir, "grid_road_SWE_5km_fromPBF.csv"), row.names = FALSE)

saveRDS(model_df2, file.path(art_dir, paste0("model_df_road_grid_counts_no_lakes_",TAG_COUNTRY,"_",TAG_RESOLUTION,"_",TAG_TIME,".rds")))
#write.csv(model_df2, file.path(art_dir, "model_df_counts_pop_road_SWE_5km_2019-2025.csv"), row.names = FALSE)
message("------------------------------- The end of 0003. ----------------------------------------")

# Below are purely optional
# -------------------------- 6) Sanity checks ----------------------------------------
#print(summary(grid_road$road_km))
#print(mean(grid_road$road_km == 0))
#print(max(grid_road$road_km))

