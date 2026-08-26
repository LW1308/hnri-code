############################################
# 0002_prepare_save_valid_grid_counts_min_area.R
# Purpose: build Sweden valid-area grid, remove ocean + lakes, join events,
#          aggregate counts, and save results.
# The latest version is any grid with less than 2km2 land area will
# be disregarded from the grid set.
############################################

# 0) Packages ------------
library(sf)
library(dplyr)
library(rnaturalearth)
library(rnaturalearthdata)
library(geodata)
library(tidyr)
library(data.table)

sf::sf_use_s2(FALSE)

############################################
# 1) User inputs --------------------

SAMPLING_TSV <- "data/processed/sampling-events-selected/sampling_SE_relJan2026.tsv"
HYDROLAKES_SHP <- "data/raw/HydroLAKES_polys_v10.gdb.zip"

YEAR_MIN <- 2016
YEAR_MAX <- 2025
BAD_PROTOCOL <- c("P20", "P60", "P62")
CELL_M <- 20000  # 5000, 10000, 20000, etc. Decide resolution
MIN_VALID_AREA_KM2 <- 2


TAG_COUNTRY <- "SWE"
TAG_CELLKM <- paste0(CELL_M / 1000, "km") # In the future it is called as TAG_RESOLUTION and being changed manually.
TAG_YEARS <- paste0(YEAR_MIN, "-", YEAR_MAX)
out_dir <- file.path("data/processed/grid_and_counts", TAG_COUNTRY, TAG_CELLKM, TAG_YEARS)
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

############################################
# 2) Load and clean sampling data ---------------

se_2016_2025 <- read.delim(
  SAMPLING_TSV,
  sep = "\t",
  quote = "",
  stringsAsFactors = FALSE
)

names(se_2016_2025) <- names(se_2016_2025) |>
  trimws() |>
  gsub("[^A-Za-z0-9]+", "_", x = _) |>
  toupper()

se_2016_2025 <- se_2016_2025 |>
  mutate(
    LONGITUDE = as.numeric(gsub(",", ".", LONGITUDE)),
    LATITUDE  = as.numeric(gsub(",", ".", LATITUDE)),
    obs_date  = as.Date(OBSERVATION_DATE),
    year      = as.integer(format(obs_date, "%Y"))
  ) |>
  filter(!is.na(LONGITUDE), !is.na(LATITUDE)) |>
  filter(year >= YEAR_MIN, year <= YEAR_MAX) |>
  filter(!(PROTOCOL_CODE %in% BAD_PROTOCOL))

se_pts_wgs <- st_as_sf(
  se_2016_2025,
  coords = c("LONGITUDE", "LATITUDE"),
  crs = 4326,
  remove = FALSE
)

############################################
# 3) Build Sweden land mask: admin ∩ Natural Earth land ----

sweden_admin_3006 <- gadm(country = "SWE", level = 0, path = tempdir()) |>
  st_as_sf() |>
  st_make_valid() |>
  st_transform(3006)

sweden_admin_wgs <- sweden_admin_3006 |>
  st_make_valid() |>
  st_transform(4326)

ne_land_wgs <- ne_download(
  scale = 10,
  type = "land",
  category = "physical",
  returnclass = "sf"
) |>
  st_make_valid() |>
  st_transform(4326)

bb <- st_bbox(sweden_admin_wgs)
bb_expand <- bb
bb_expand[c("xmin", "xmax")] <- bb[c("xmin", "xmax")] + c(-2, 2)
bb_expand[c("ymin", "ymax")] <- bb[c("ymin", "ymax")] + c(-2, 2)

# crop natural earth landmask to the bbox expansion
ne_land_clip <- st_crop(ne_land_wgs, bb_expand) 
land_union <- st_union(st_geometry(ne_land_clip))

sweden_landmask_wgs <- st_intersection(st_geometry(sweden_admin_wgs), land_union)

sweden_landmask_3006 <- sweden_landmask_wgs |>
  st_transform(3006) |>
  st_make_valid() |>
  st_buffer(0)

############################################
# 4) Land-only event prefilter: removes ocean/sea ----

inside_land <- st_within(se_pts_wgs, sweden_landmask_wgs, sparse = FALSE)[, 1]
se_pts_land_wgs <- se_pts_wgs[inside_land, ]
se_pts_land_3006 <- st_transform(se_pts_land_wgs, 3006)

message(
  "Kept points on Sweden land mask: ",
  sum(inside_land), " / ", length(inside_land),
  " (", round(mean(inside_land), 3), ")"
)

############################################
# 5) Build grid clipped to Sweden land mask -------------------
# Generate the grid with the designed resolution
g <- st_make_grid(sweden_landmask_3006, cellsize = CELL_M, square = TRUE)

grid_raw <- st_sf(grid_id = seq_along(g), geometry = g) |>
  st_intersection(sweden_landmask_3006) |>
  st_make_valid() |>
  mutate(
    A_land_including_lakes_km2 = as.numeric(st_area(geometry) / 1e6) #This is the landarea within the SWEadmin region. 
  )

############################################
# 6) Load lakes and build lake mask ------------------

lakes_wgs <- st_read(HYDROLAKES_SHP, quiet = TRUE) |>
  st_make_valid() |>
  st_transform(4326)

grid_wgs_bbox <- st_bbox(st_transform(grid_raw, 4326))
bb2 <- grid_wgs_bbox
bb2[c("xmin", "xmax")] <- grid_wgs_bbox[c("xmin", "xmax")] + c(-2, 2)
bb2[c("ymin", "ymax")] <- grid_wgs_bbox[c("ymin", "ymax")] + c(-2, 2)

lakes_3006 <- lakes_wgs |>
  st_crop(bb2) |>
  st_transform(st_crs(grid_raw)) |>
  st_make_valid()

# Union lake geometries once; this is used both for area and for removing lake surfaces.
lakes_union_3006 <- st_union(st_geometry(lakes_3006)) |>
  st_make_valid() |>
  st_buffer(0)

############################################
# 7) Compute valid area = land mask minus lakes ----------------------

# lake area per grid
lake_part <- st_intersection(grid_raw, lakes_union_3006)

lake_area <- lake_part |>
  mutate(lake_km2_part = as.numeric(st_area(geometry) / 1e6)) |>
  st_drop_geometry() |>
  group_by(grid_id) |>
  summarise(lake_km2 = sum(lake_km2_part), .groups = "drop")

grid_valid <- grid_raw |>
  left_join(lake_area, by = "grid_id") |>
  mutate(
    lake_km2 = ifelse(is.na(lake_km2), 0, lake_km2),
    lake_ratio = ifelse(A_land_including_lakes_km2 > 0, lake_km2 / A_land_including_lakes_km2, NA_real_),
    A_valid_km2 = pmax(A_land_including_lakes_km2 - lake_km2, 0) # This is the A_s that is written in the formula.
  ) # here A_valid_km2 is equivalent to the A_with_no_lakes_XXXXXX in the previous work

grid_with_lake_stats <- grid_valid

#####################################################################################
# NEW FEATURE AFTER 11th August* -------------------------------------
# Drop cells based directly on their FINAL valid land area.
# This catches small cells regardless of the cause:
# coastlines/admin-boundary clipping, lakes, or their combinations
#########################################################################################

if (!is.numeric(MIN_VALID_AREA_KM2) ||
    length(MIN_VALID_AREA_KM2) != 1 ||
    is.na(MIN_VALID_AREA_KM2) ||
    MIN_VALID_AREA_KM2 < 0) {
  stop("MIN_VALID_AREA_KM2 must be a single non-negative numeric value.")
}

full_cell_area_km2 <- (CELL_M * CELL_M) / 1e6
if (MIN_VALID_AREA_KM2 > full_cell_area_km2) {
  stop(
    "MIN_VALID_AREA_KM2 (", MIN_VALID_AREA_KM2,
    " km2) is larger than the area of a full grid cell (",
    full_cell_area_km2, " km2)."
  )
}

drop_ids <- grid_valid |>
  st_drop_geometry() |>
  filter(is.na(A_valid_km2) | A_valid_km2 < MIN_VALID_AREA_KM2) |>
  pull(grid_id)


message(
  "Grid cells with valid land area < ", MIN_VALID_AREA_KM2,
  " km2 to drop: ", length(drop_ids)
)

grid_valid <- grid_valid |>
  filter(!(grid_id %in% drop_ids))

# From here onward, every retained grid has A_valid_km2 >= MIN_VALID_AREA_KM2.


############################################
# 8) Join event points to valid lake-free grid -------------------------

# Here those events happen in the positions which receive no grid_id and are excluded.
se_pts_valid_joined_3006 <- st_join(
  se_pts_land_3006,
  grid_valid |> select(grid_id, A_valid_km2),
  join = st_within,
  left = FALSE
)

message(
  "Kept points in retained valid-area grids: ",
  nrow(se_pts_valid_joined_3006), " / ", nrow(se_pts_land_3006),
  " (", round(nrow(se_pts_valid_joined_3006) / nrow(se_pts_land_3006), 3), ")"
)

# A WGS84 sf version for saving and GIS checks.
se_pts_valid_joined_wgs <- st_transform(se_pts_valid_joined_3006, 4326)

############################################
# 9) Aggregate counts by year x valid grid -----------

counts_valid <- se_pts_valid_joined_3006 |>
  st_drop_geometry() |>
  filter(!is.na(grid_id), !is.na(year)) |>
  count(year, grid_id, name = "n_events")

# Use the requested full year range, not only years with observations.
years <- YEAR_MIN:YEAR_MAX

# The combination of units and the counts of sampling event in each unit 
grid_counts_valid <- grid_valid |>
  st_drop_geometry() |>
  select(grid_id, A_land_including_lakes_km2, lake_km2, lake_ratio, A_valid_km2) |>
  crossing(year = years) |>
  left_join(counts_valid, by = c("grid_id", "year")) |>
  mutate(
    n_events = ifelse(is.na(n_events), 0L, n_events),
    n_log = log1p(n_events)
  ) |>
  left_join(grid_valid, by = c("grid_id", "A_land_including_lakes_km2", "lake_km2", "lake_ratio", "A_valid_km2")) |>
  st_as_sf()

############################################
# 10) Save results ------------------

landmask_path <- file.path(out_dir, paste0("landmask_", TAG_COUNTRY, "_EPSG3006.gpkg"))
st_write(st_sf(geometry = sweden_landmask_3006), landmask_path, delete_dsn = TRUE, quiet = TRUE)

# Raw grid with lake diagnostics, before lake surfaces are removed.
grid_raw_path <- file.path(out_dir, paste0("grid_land_including_lakes_", TAG_COUNTRY, "_", TAG_CELLKM, "_EPSG3006.gpkg"))
st_write(grid_with_lake_stats, grid_raw_path, delete_dsn = TRUE, quiet = TRUE)

# Final valid-area grid: A_valid_km2 is the effective area; cells below MIN_VALID_AREA_KM2 are removed.
grid_valid_path <- file.path(out_dir, paste0("grid_valid_no_lakes_", TAG_COUNTRY, "_", TAG_CELLKM, "_EPSG3006.gpkg"))
st_write(grid_valid, grid_valid_path, delete_dsn = TRUE, quiet = TRUE)
saveRDS(grid_valid, file.path(out_dir, paste0("grid_valid_no_lakes_", TAG_COUNTRY, "_", TAG_CELLKM, "_EPSG3006.rds")))

# Final valid events only: outside ocean/sea and outside filtered out grids.
events_valid_path <- file.path(out_dir, paste0("events_points_valid_no_lakes_", TAG_COUNTRY, "_", TAG_YEARS, "_EPSG4326.gpkg"))
st_write(se_pts_valid_joined_wgs, events_valid_path, delete_dsn = TRUE, quiet = TRUE)

# Non-geometry event table. This is the event-level table. With grid_id to locate
events_valid_tbl <- se_pts_valid_joined_3006 |>
  st_drop_geometry() |>
  select(year, OBSERVATION_DATE, PROTOCOL_CODE, grid_id, A_valid_km2, LONGITUDE, LATITUDE, everything())

saveRDS(events_valid_tbl, file.path(out_dir, paste0("events_table_valid_no_lakes_", TAG_COUNTRY, "_", TAG_YEARS, ".rds")))
write.csv(events_valid_tbl, file.path(out_dir, paste0("events_table_valid_no_lakes_", TAG_COUNTRY, "_", TAG_YEARS, ".csv")), row.names = FALSE)

# Grid x year counts table. (sf and tbl)
grid_counts_valid_tbl <- grid_counts_valid |>
  st_drop_geometry()

saveRDS(grid_counts_valid_tbl, file.path(out_dir, paste0("grid_counts_valid_no_lakes_", TAG_COUNTRY, "_", TAG_CELLKM, "_", TAG_YEARS, ".rds")))
write.csv(grid_counts_valid_tbl, file.path(out_dir, paste0("grid_counts_valid_no_lakes_", TAG_COUNTRY, "_", TAG_CELLKM, "_", TAG_YEARS, ".csv")), row.names = FALSE)

grid_counts_valid_path <- file.path(out_dir, paste0("grid_counts_valid_no_lakes_", TAG_COUNTRY, "_", TAG_CELLKM, "_", TAG_YEARS, ".gpkg"))
st_write(grid_counts_valid, grid_counts_valid_path, delete_dsn = TRUE, quiet = TRUE)

# A small metadata file.
metadata <- list(
  country = TAG_COUNTRY,
  year_min = YEAR_MIN,
  year_max = YEAR_MAX,
  cell_m = CELL_M,
  crs_metric = "EPSG:3006",
  effective_area_column = "A_valid_km2",
  event_filter = "within Sweden land mask and outside full HydroLAKES polygons",
  bad_protocol_removed = BAD_PROTOCOL,
  output_dir = out_dir
)
saveRDS(metadata, file.path(out_dir, "metadata.rds"))

message("Saved valid-area artifacts to: ", out_dir)
# End ---------------------------------------------
