############################################
# 0) Packages ----
# ocean / lakes within sweden removal
############################################
# Core spatial
library(sf)
library(dplyr)
library(ggplot2)

# Natural Earth land polygons (ocean removal)
library(rnaturalearth)
library(rnaturalearthdata)

library(geodata)

# For making full grid_id x year table
library(tidyr)

# (Optional) Faster reading if sampling file is huge
library(data.table)

# Use GEOS (planar) instead of s2 for robust topology in this workflow
sf::sf_use_s2(FALSE)

############################################
# 1) User inputs ----
############################################
# 1.1 Sampling data (already filtered to Sweden in the workflow)

# here: read from a TSV exported earlier (0001)
se_2016_2025 <- read.delim("data/processed/sampling-events-selected/sampling_SE_relJan2026.tsv", sep = "\t", quote = "", stringsAsFactors = FALSE)
# Normalize column names (robust for spaces/dots) 
names(se_2016_2025) <- names(se_2016_2025) |>
  trimws() |>
  gsub("[^A-Za-z0-9]+", "_", x = _) |>
  toupper()

# Quick check: show key columns
# names(se_2016_2025)
# 1.2 Year range 
YEAR_MIN <- 2016
YEAR_MAX <- 2025

# 1.3 Protocol codes to exclude (eBird Metadata. as decided)
BAD_PROTOCOL <- c("P20", "P60", "P62")

# 1.4 Grid size in meters; Here is the resolution option.
CELL_M <- 5000 # 10000, 20000

############################################
# 2) Load boundaries ----
############################################
# 2.1 Sweden administrative boundary (GADM)
# Have sweden_land from GADM.
# If you need to load it from file (sometimes there can be a server error), do it here (examples):
# sweden_land <- st_read("path_to_gadm_sweden_level0.gpkg")
sweden_land <- gadm(country = "SWE", level = 0, path = tempdir()) %>%
  st_as_sf() %>%
  st_make_valid() %>%
  st_transform(3006)

# Ensure it is valid and in WGS84 (4326) for clipping/landmask building
sweden_admin_wgs <- sweden_land |>
  st_make_valid() |>
  st_transform(4326)

# 2.2 Natural Earth "land" polygons (global land mask)
# This layer is designed to represent land (incl. major islands) -> removes ocean/sea
ne_land_wgs <- ne_download(
  scale = 10, type = "land", category = "physical", returnclass = "sf"
) |>
  st_make_valid() |>
  st_transform(4326) # a global land polygon

############################################
# 3) Build Sweden land mask (admin ∩ land) ----
############################################
# Key idea:
#   Sweden land mask = (Sweden administrative boundary) ∩ (Global land polygons)
# Do this in WGS84, but crop land polygons to Sweden bbox first (much faster + more stable).
bb <- st_bbox(sweden_admin_wgs)
bb_expand <- bb
bb_expand[c("xmin","xmax")] <- bb[c("xmin","xmax")] + c(-2, 2)
bb_expand[c("ymin","ymax")] <- bb[c("ymin","ymax")] + c(-2, 2)

ne_land_clip <- st_crop(ne_land_wgs, bb_expand)

# Union the clipped land to reduce geometry complexity
land_union <- st_union(st_geometry(ne_land_clip))

# Intersection to get Sweden land mask
sweden_landmask_wgs <- st_intersection(st_geometry(sweden_admin_wgs), land_union)

# Fix landmask geometry in a projected CRS (meters)
sweden_landmask_3006 <- sweden_landmask_wgs |>
  st_transform(3006) |>
  st_make_valid()

# buffer(0) (often helps topology), make geometry clean 
sweden_landmask_3006 <- st_buffer(sweden_landmask_3006, 0)
############################################
# 4) Prepare points: clean + filter + landmask-only ----
############################################
# 4.1 Basic cleaning: lat/lon numeric + filter years + filter protocols
se_clean <- se_2016_2025 |>
  mutate(
    LONGITUDE = as.numeric(gsub(",", ".", LONGITUDE)),
    LATITUDE  = as.numeric(gsub(",", ".", LATITUDE)),
    obs_date  = as.Date(OBSERVATION_DATE),
    year      = as.integer(format(obs_date, "%Y"))
  ) |>
  filter(!is.na(LONGITUDE), !is.na(LATITUDE)) |>
  filter(year >= YEAR_MIN, year <= YEAR_MAX) |>
  filter(!(`PROTOCOL_CODE` %in% BAD_PROTOCOL))

# 4.2 Convert to sf points (WGS84, 4326)
se_pts_wgs <- st_as_sf(
  se_clean,
  coords = c("LONGITUDE", "LATITUDE"),
  crs = 4326,
  remove = FALSE
)

# 4.3 Land-only filter: keep points within Sweden land mask
inside_land <- st_within(se_pts_wgs, sweden_landmask_wgs, sparse = FALSE)[,1]
se_pts_land_wgs <- se_pts_wgs[inside_land, ]

message("Kept points on Sweden land mask: ",
        sum(inside_land), " / ", length(inside_land),
        " (", round(mean(inside_land), 3), ")")

############################################
# 5) Build 5km grid(or other specific resolution) for Sweden landmask ----
############################################
# IMPORTANT: build grid on Sweden landmask (not on admin polygon alone),
# so islands are included and ocean is excluded from the start.
# Do it in EPSG:3006 (meters) for perfect 5km cells.

sweden_landmask_3006 <- st_transform(sweden_landmask_wgs, 3006)

# Create full square grid covering the landmask bbox, CELL_M is the chosen length in meter
g <- st_make_grid(sweden_landmask_3006, cellsize = CELL_M, square = TRUE)

# Clip to landmask -> boundary cells become irregular, as expected
grid_5km_se <- st_sf(grid_id = seq_along(g), geometry = g) |>
  st_intersection(sweden_landmask_3006) |>
  st_make_valid()
#5km here is the chosen one.

############################################
# 6) Compute effective land area A_s for each grid cell ----
############################################
# Definition:
# NOTICE: HERE A_s is not the A_s in the article, it is the meaning below.
#         Sorry for the inconvenience
#   A_s = Area( G_s ∩ Sweden_landmask )
# Here grid_5km_se already equals (G_s ∩ landmask), so:
#   A_s = Area(grid_5km_se)
# This is clean and avoids extra intersection again.

grid_5km_se <- grid_5km_se %>%
  mutate(
    A_s_km2 = as.numeric(st_area(.) / 1e6)  # km^2
  )

# Sanity check: max should be close to 25 km^2(or the resolution chosen) (interior full cells)
# summary(grid_5km_se$A_s_km2)

############################################
# 7) Join points to grid + aggregate counts ----
############################################
# 7.1 Project land points to 3006 for joining
se_pts_land_3006 <- st_transform(se_pts_land_wgs, 3006)

# 7.2 Spatial join (point -> grid_id)
se_pts_joined <- st_join(se_pts_land_3006, grid_5km_se["grid_id"], join = st_within)

#message("Point-to-grid match rate (after land filter): ",
#        round(mean(!is.na(se_pts_joined$grid_id)), 3)) #check are they really assigned with ids


# 7.3 Aggregate counts by year x grid_id, which will be the response variable for each unit
counts <- se_pts_joined |>
  st_drop_geometry() |>
  filter(!is.na(grid_id), !is.na(year)) |>
  count(year, grid_id, name = "n_events")

# 7.4 Create full grid_id x year table, then join counts
years <- sort(unique(counts$year))

grid_counts <- grid_5km_se |>
  st_drop_geometry() |>
  select(grid_id, A_s_km2) |>
  crossing(year = years) |>
  left_join(counts, by = c("grid_id","year")) |>
  mutate(
    n_events = ifelse(is.na(n_events), 0, n_events),
    n_log = log1p(n_events)
  ) |>
  left_join(grid_5km_se, by = c("grid_id","A_s_km2")) |>
  st_as_sf()

############################################
# 8) Visual checks (keep one final section) (Need moving)----
############################################
# 8.1 Map sampling intensity by grid, faceted by year (only non-empty cells)
grid_plot <- grid_counts |>
  filter(n_events > 0)

p1 <- ggplot(grid_plot) +
  geom_sf(aes(fill = n_log), color = NA) +
  facet_wrap(~year) +
  scale_fill_viridis_c(name = "log(1 + events)") +
  theme_minimal() +
  labs(title = "Sweden sampling events per 5km grid (land-only, protocol-filtered)")

print(p1)

# 8.2 Optional: map effective land area A_s (single map) 
p2 <- ggplot(grid_5km_se) +
  geom_sf(aes(fill = A_s_km2), color = NA) +
  scale_fill_viridis_c(name = "A_s (km^2)") +
  theme_minimal() +
  labs(title = "Effective land area A_s per 5km grid (Sweden landmask)")

print(p2)

######################################
#Leaflet version
library(leaflet)
years <- sort(unique(grid_plot$year))

grid_leaf_all <- grid_plot %>% st_transform(4326)
pal <- colorNumeric("viridis", domain = grid_leaf_all$n_log, na.color = "transparent")

m <- leaflet(options = leafletOptions(preferCanvas = TRUE)) %>%
  addProviderTiles(providers$CartoDB.Positron)

for (yy in years) {
  df_y <- grid_leaf_all %>% filter(year == yy)
  m <- m %>%
    addPolygons(
      data = df_y,
      group = as.character(yy),
      fillColor = ~pal(n_log),
      fillOpacity = 0.7,
      color = "#333333", weight = 0.2, opacity = 0.5,
      popup = ~paste0("Year: ", yy,
                      "<br>Grid: ", grid_id,
                      "<br>Events: ", n_events)
    )
}

m %>%
  addLayersControl(
    overlayGroups = as.character(years),
    options = layersControlOptions(collapsed = FALSE)
  ) %>%
  hideGroup(as.character(years[-1])) %>%
  addLegend("bottomright", pal = pal, values = grid_leaf_all$n_log,
            title = "log(1+events)", opacity = 0.8)


############################################
# 10) Remove "all-lake" grids using HydroLAKES -----
#
############################################
HYDROLAKES_SHP <- "data/raw/HydroLAKES_polys_v10.gdb.zip"


# 10.2 Read lakes and crop to Sweden vicinity (do in WGS84 first)
lakes_wgs <- st_read(HYDROLAKES_SHP, quiet = TRUE) |>
  st_make_valid() |>
  st_transform(4326)

# crop to a slightly expanded bbox of your Sweden landmask / grid (WGS84)
grid_wgs_bbox <- st_bbox(st_transform(grid_5km_se, 4326))
bb2 <- grid_wgs_bbox
bb2[c("xmin","xmax")] <- grid_wgs_bbox[c("xmin","xmax")] + c(-2, 2)
bb2[c("ymin","ymax")] <- grid_wgs_bbox[c("ymin","ymax")] + c(-2, 2)

lakes_wgs <- st_crop(lakes_wgs, bb2)

# 10.3 Transform lakes to your working CRS (EPSG:3006) for area calculations
lakes_3006 <- lakes_wgs |>
  st_transform(st_crs(grid_5km_se)) |>
  st_make_valid()

# 10.4 Compute lake area inside each grid cell

lake_part <- st_intersection(grid_5km_se, lakes_3006)
lake_part$lake_km2_part <- as.numeric(st_area(lake_part) / 1e6) 

lake_area <- lake_part |>
  st_drop_geometry() |>
  group_by(grid_id) |> #sum together all parts of a lake in the same grid
  summarise(lake_km2 = sum(lake_km2_part), .groups = "drop")

# 10.5 Join back and flag all-lake grids
grid_5km_se <- grid_5km_se |>
  left_join(lake_area, by = "grid_id") |>
  mutate(
    lake_km2 = ifelse(is.na(lake_km2), 0, lake_km2),
    lake_ratio = ifelse(A_s_km2 > 0, lake_km2 / A_s_km2, NA_real_),
    A_land_no_lakes_km2 = pmax(A_s_km2 - lake_km2, 0) # This is the A_s that is written in the formula.
  )

# Define "all-lake" with tolerance (numerical robustness)
TH <- 0.999  # 99.9% lake coverage inside the (landmask-clipped) cell, we call this grid is "all (made of) lake"
drop_ids <- grid_5km_se |>
  st_drop_geometry() |>
  filter(!is.na(lake_ratio) & lake_ratio >= TH) |>
  pull(grid_id)

message("All-lake (or ~all-lake) grids to drop: ", length(drop_ids))

# 10.6 Filter grids and downstream grid_counts
grid_5km_se_keep <- grid_5km_se |>
  filter(!(grid_id %in% drop_ids))

grid_counts_keep <- grid_counts |>
  filter(!(grid_id %in% drop_ids))

# QUICK check
#summary(grid_5km_se$lake_ratio)
#table(grid_5km_se$lake_ratio >= 0.999, useNA = "ifany")

# Lake_ratio check plot (Moving)
ggplot(grid_5km_se) +
  geom_sf(aes(fill = lake_ratio), color = NA) +
  scale_fill_viridis_c(na.value = "transparent") +
  theme_minimal() +
  labs(title = "Lake coverage ratio per 5km grid", fill = "lake_ratio")


#################################################################
# 11) Save the results (PROBLEM, NOT VALID ONES ONLY)----------
#################################################################
dir.create("data/processed/grid_and_counts", showWarnings = FALSE, recursive = TRUE)

# Country + Grid + Year
TAG_COUNTRY <- "SWE"
TAG_CELLKM <- paste0(CELL_M/1000, "km")
TAG_YEARS <- paste0(YEAR_MIN, "-", YEAR_MAX)


out_dir <- file.path("data/processed/grid_and_counts/", TAG_COUNTRY, TAG_CELLKM, TAG_YEARS)
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

# 11.1 landmask save (land mask, remove the sea/ocean) -----------
landmask_path <- file.path(out_dir, paste0("landmask_", TAG_COUNTRY, "_EPSG3006.gpkg"))
st_write(sweden_landmask_3006, landmask_path, delete_dsm = TRUE)

# 11.2 Save the final grids (incl. lake area/valid area/grid_id)
grid_path <- file.path(out_dir, paste0("grid_", TAG_COUNTRY, "_", TAG_CELLKM, "_EPSG3006.gpkg"))
# grid_5km_se with lakes' info but not removed from
st_write(grid_5km_se, grid_path, delete_dsn = TRUE)
# maybe faster, if RDS version is used
# saveRDS(grid_5km_se, file.path(out_dir, paste0("grid_", TAG_COUNTRY, "_", TAG_CELLKM, "_EPSG3006.rds")))

# 11.3 Save the sampling event points  -------------
# sf version (keep geometry) (with grid_id, no ocean, in ll)
pts_path <- file.path(out_dir, paste0("events_points_land_", TAG_COUNTRY, "_", TAG_YEARS, "_EPSG4326.gpkg"))
st_write(se_pts_land_wgs, pts_path, delete_dsn = TRUE)

#non geometry list version 
# joined -> geometry(meter) 
events_tbl <- se_pts_joined |>
  st_drop_geometry() |>
  select(year, OBSERVATION_DATE, PROTOCOL_CODE, grid_id, LONGITUDE, LATITUDE, everything())
# other formats/versions
saveRDS(events_tbl, file.path(out_dir, paste0("events_table_", TAG_COUNTRY, "_", TAG_YEARS, ".rds")))
#write.csv(events_tbl, file.path(out_dir, paste0("events_table_", TAG_COUNTRY, "_", TAG_YEARS, ".csv")), row.names = FALSE)

# 11.4 grid x counting table -------------
grid_counts_tbl <- grid_counts |> st_drop_geometry()
saveRDS(grid_counts_tbl, file.path(out_dir, paste0("grid_counts_", TAG_COUNTRY, "_", TAG_CELLKM, "_", TAG_YEARS, ".rds")))
write.csv(grid_counts_tbl, file.path(out_dir, paste0("grid_counts_", TAG_COUNTRY, "_", TAG_CELLKM, "_", TAG_YEARS, ".csv")), row.names = FALSE)
# save a sf version

grid_counts_path <- file.path(out_dir, paste0("grid_counts_", TAG_COUNTRY, "_", TAG_CELLKM, "_", TAG_YEARS, ".gpkg"))
st_write(grid_counts, grid_counts_path, delete_dsn = TRUE)

message("Saved artifacts to: ", out_dir)

# End ----
############################################