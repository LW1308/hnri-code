###############################################
# 0402_plot_raw_natura2000.R
# Purpose: read raw n2k and save plots.
#          This script does not recompute the grid or counts.
##############################################

# 1) Initializing and reading ------------------------------------
suppressPackageStartupMessages({
  library(sf)
  library(dplyr)
  library(ggplot2)
})

sf_use_s2(FALSE)

art_dir <- "data/processed/grid_and_counts/SWE/5km/2016-2025"

grid_path <- file.path(art_dir, "grid_valid_no_lakes_SWE_5km_EPSG3006.rds")

get_natura_path <- function(year, base_dir) {
  folder <- paste0("Natura2000_end", year, "_gpkg")
  file <- paste0("Natura2000_end", year, ".gpkg")
  full_path <- file.path(base_dir, folder, file)
  return(full_path)
}
# year should be in the YYYY form between 2016-2024
# 2025 is the same as 2024, this is the simplication since 2025 has not been published yet

n2k_base_path <- "data/raw/conservation_data/natura2000_updated/"
years <- 2016:2024

natura_list <- lapply(years, function(y) {
  path <- get_natura_path(y, n2k_base_path)
  st_read(path)
})

names(natura_list) <- years # then use "2016" as index
natura_list[["2025"]] <- natura_list[["2024"]]


fig_dir <- file.path("outputs/figures/n2k_raw")
dir.create(fig_dir, showWarnings = FALSE, recursive = TRUE)


message("Reading saved results ...")
grid_3006 <- readRDS(grid_path)

# Join for mapping
grid_map <- grid_3006 %>%
  left_join(n2k_by_grid, by = "grid_id")
# ------------------------ 2) Quick sanity checks --------------------
message("Quick checks ...")
message("NA in n2k_area_km2 (should be 0): ", sum(is.na(grid_map$n2k_area_km2)))
message("Max n2k_area_km2: ", max(grid_map$n2k_area_km2, na.rm = TRUE))
message("Max n2k_ratio: ", max(grid_map$n2k_ratio, na.rm = TRUE))

# ------------------------ 3) Maps ------------------------------------------
# A) Ratio map
p_ratio <- ggplot(grid_map) +
  geom_sf(aes(fill = n2k_ratio), color = NA) +
  labs(title = "Natura2000 coverage ratio (n2k_ratio) by 5km grid") +
  theme_minimal()

print(p_ratio)
ggsave(filename = file.path(fig_dir, "map_n2k_ratio.png"), plot = p_ratio,
       width = 7, height = 9, dpi = 200)

# B) Area map
p_area <- ggplot(grid_map) +
  geom_sf(aes(fill = n2k_area_km2), color = NA) +
  labs(title = "Natura2000 coverage area (km^2) by 5km grid") +
  theme_minimal()

print(p_area)
ggsave(filename = file.path(fig_dir, "map_n2k_area_km2.png"), plot = p_area,
       width = 7, height = 9, dpi = 200)

# ------------------- 4) Histograms --------------------------------
png(file.path(fig_dir, "hist_n2k_ratio.png"), width = 900, height = 600)
hist(grid_map$n2k_ratio, breaks = 50, main = "Histogram of n2k_ratio", xlab = "n2k_ratio")
dev.off()

png(file.path(fig_dir, "hist_n2k_area_km2.png"), width = 900, height = 600)
hist(grid_map$n2k_area_km2, breaks = 50, main = "Histogram of n2k_area_km2", xlab = "km^2")
dev.off()
# ------------------------ 5) Zoom-in overlay plot --------------------
# No need of Natura union: draw a local window with grid boundary
# n2k_ratio > 0 covered with red
set.seed(1)
one <- grid_3006[sample(nrow(grid_3006), 1), ]
bb <- st_bbox(st_buffer(one, dist = 50000))  # 50 km

grid_zoom <- st_crop(grid_map, bb)

png(file.path(fig_dir, "zoom_grid_ratio_overlay.png"), width = 900, height = 900)
plot(st_geometry(grid_zoom), border = "grey", main = "Zoom: grids (grey) + covered grids (red)")
covered <- grid_zoom %>% filter(n2k_ratio > 0)
if (nrow(covered) > 0) {
  plot(st_geometry(covered), add = TRUE, col = rgb(1, 0, 0, 0.35), border = NA)
}
dev.off()

message("Done. Figures saved in: ", fig_dir)

