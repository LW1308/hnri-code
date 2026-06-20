############################################
# 0401_plot_map_and_raw_event.R
# Purpose: read saved valid-area results and save plots.
#          This script does not recompute the grid or counts.
############################################

library(sf)
library(dplyr)
library(ggplot2)
library(leaflet)
library(htmlwidgets)

############################################
# 1) User inputs, directory ----

YEAR_MIN <- 2016
YEAR_MAX <- 2025
CELL_M <- 5000 # 10000, 20000
TAG_COUNTRY <- "SWE"
TAG_CELLKM <- paste0(CELL_M / 1000, "km")
TAG_YEARS <- paste0(YEAR_MIN, "-", YEAR_MAX)

read_dir <- file.path("data/processed/grid_and_counts/", TAG_COUNTRY, TAG_CELLKM, TAG_YEARS) 
out_dir <- file.path("outputs/figures/map_and_event", TAG_COUNTRY, TAG_CELLKM, TAG_YEARS)
plot_dir <- file.path(out_dir)
dir.create(plot_dir, showWarnings = FALSE, recursive = TRUE)

############################################
# 2) Read saved outputs ----------

grid_valid <- st_read(
  file.path(read_dir, paste0("grid_valid_no_lakes_", TAG_COUNTRY, "_", TAG_CELLKM, "_EPSG3006.gpkg")),
  quiet = TRUE
)

grid_counts_valid <- st_read(
  file.path(read_dir, paste0("grid_counts_valid_no_lakes_", TAG_COUNTRY, "_", TAG_CELLKM, "_", TAG_YEARS, ".gpkg")),
  quiet = TRUE
)

grid_plot <- grid_counts_valid |>
  filter(n_events > 0)

############################################
# 3) Static maps ---------

p1 <- ggplot(grid_plot) +
  geom_sf(aes(fill = n_log), color = NA) +
  facet_wrap(~year) +
  scale_fill_viridis_c(name = "log(1 + events)") +
  theme_minimal() +
  labs(title = paste0("Sweden sampling events per ", TAG_CELLKM, " valid grid, outside lakes"))

print(p1)
ggsave(
  filename = file.path(plot_dir, paste0("sampling_events_valid_no_lakes_", TAG_COUNTRY, "_", TAG_CELLKM, "_", TAG_YEARS, ".png")),
  plot = p1,
  width = 14,
  height = 10,
  dpi = 300
)

p2 <- ggplot(grid_valid) +
  geom_sf(aes(fill = A_valid_km2), color = NA) +
  scale_fill_viridis_c(name = "A_valid (km²)") +
  theme_minimal() +
  labs(title = paste0("Effective valid area per ", TAG_CELLKM, " grid, Sweden, lakes removed"))

print(p2)
ggsave(
  filename = file.path(plot_dir, paste0("effective_valid_area_no_lakes_", TAG_COUNTRY, "_", TAG_CELLKM, ".png")),
  plot = p2,
  width = 8,
  height = 10,
  dpi = 300
)

p3 <- ggplot(grid_valid) +
  geom_sf(aes(fill = lake_ratio), color = NA) +
  scale_fill_viridis_c(na.value = "transparent") +
  theme_minimal() +
  labs(title = paste0("Lake coverage ratio per ", TAG_CELLKM, " grid"), fill = "lake_ratio")

print(p3)
ggsave(
  filename = file.path(plot_dir, paste0("lake_ratio_", TAG_COUNTRY, "_", TAG_CELLKM, ".png")),
  plot = p3,
  width = 8,
  height = 10,
  dpi = 300
)

############################################
# 4) Leaflet map saved as HTML ----------
# Used in some stage since it's interesting, but it's hard to be included in the printed version
years <- sort(unique(grid_plot$year))
grid_leaf_all <- grid_plot |> st_transform(4326)
pal <- colorNumeric("viridis", domain = grid_leaf_all$n_log, na.color = "transparent")

m <- leaflet(options = leafletOptions(preferCanvas = TRUE)) |>
  addProviderTiles(providers$CartoDB.Positron)

for (yy in years) {
  df_y <- grid_leaf_all |> filter(year == yy)
  m <- m |>
    addPolygons(
      data = df_y,
      group = as.character(yy),
      fillColor = ~pal(n_log),
      fillOpacity = 0.7,
      color = "#333333",
      weight = 0.2,
      opacity = 0.5,
      popup = ~paste0(
        "Year: ", yy,
        "<br>Grid: ", grid_id,
        "<br>Events: ", n_events,
        "<br>A_valid_km2: ", round(A_valid_km2, 3)
      )
    )
}

m <- m |>
  addLayersControl(
    overlayGroups = as.character(years),
    options = layersControlOptions(collapsed = FALSE)
  ) |>
  hideGroup(as.character(years[-1])) |>
  addLegend(
    "bottomright",
    pal = pal,
    values = grid_leaf_all$n_log,
    title = "log(1+events)",
    opacity = 0.8
  )

saveWidget(
  m,
  file = file.path(plot_dir, paste0("leaflet_sampling_events_valid_no_lakes_", TAG_COUNTRY, "_", TAG_CELLKM, "_", TAG_YEARS, ".html")),
  selfcontained = TRUE
)

message("Saved plots to: ", plot_dir)
# End ----
