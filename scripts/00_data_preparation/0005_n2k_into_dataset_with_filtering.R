###############################################
# 0005_n2k_into_dataset_with_filtering.R
#

# This is to get n2k, the proxy of protected area,
# into the model fit dataset (model_df)
# This script will also allow a filtering process
# The filter is Gaussian kernel
###############################################
# 1) Initializing -----------------------------------------------------------
library(sf)
library(dplyr)
library(tidyr)
library(purrr)
library(terra)

sf::sf_use_s2(FALSE)

TAG_COUNTRY <- "SWE"
TAG_RESOLUTION <- "20km"
TAG_TIME <- "2016-2025"

grid_path <- file.path("data/processed/grid_and_counts", TAG_COUNTRY, TAG_RESOLUTION, TAG_TIME)

grid_use <- st_read(file.path(grid_path, paste0("grid_valid_no_lakes_",TAG_COUNTRY,"_",TAG_RESOLUTION,"_EPSG3006.gpkg")))

n2k_root_path <- file.path("data/raw/conservation_data/natura2000_updated")

# remember 2025 is replaced by 2024, since 2025 is not available
n2k_paths <- c(
  "2016" = file.path(n2k_root_path, "Natura2000_end2016_gpkg/Natura2000_end2016.gpkg"),
  "2017" = file.path(n2k_root_path, "Natura2000_end2017_gpkg/Natura2000_end2017.gpkg"),
  "2018" = file.path(n2k_root_path, "Natura2000_end2018_gpkg/Natura2000_end2018.gpkg"),  
  "2019" = file.path(n2k_root_path, "Natura2000_end2019_gpkg/Natura2000_end2019.gpkg"),
  "2020" = file.path(n2k_root_path, "Natura2000_end2020_gpkg/Natura2000_end2020.gpkg"),
  "2021" = file.path(n2k_root_path, "Natura2000_end2021_gpkg/Natura2000_end2021.gpkg"),
  "2022" = file.path(n2k_root_path, "Natura2000_end2022_gpkg/Natura2000_end2022.gpkg"),  
  "2023" = file.path(n2k_root_path, "Natura2000_end2023_gpkg/Natura2000_end2023.gpkg"),
  "2024" = file.path(n2k_root_path, "Natura2000_end2024_gpkg/Natura2000_end2024.gpkg"),
  "2025" = file.path(n2k_root_path, "Natura2000_end2024_gpkg/Natura2000_end2024.gpkg")
  # 2025 is just a copy, so it can be dealt with in a smarter way
  # But if it becomes available one day one can just make use of it directly.
  # change the path
  )

n2k_paths_real<- n2k_paths[names(n2k_paths) != "2025"] # only in this 
# replicated 2025 case.

# 2) Terra version of grid (This is to speed up everything, st_intersection takes forever) ----------
grid_vect <- terra::vect(grid_use)

# 3) Raster-based function definitions --------------------------------------

calc_n2k_raw_one_year_raster <- function(grid_sf,
                                         natura_path,
                                         year,
                                         denom_col = "A_valid_km2",
                                         id_col = "grid_id",
                                         raster_res_m = 100){
  message("Reading Natura2000 for year ", year)
  
  # Convert grid to terra vector
  grid_vect <- terra::vect(grid_sf)
  
  # Read Natura2000 as terra vector
  n2k <- terra::vect(natura_path)
  
  # Project Natura2000 to grid CRS
  n2k <- terra::project(n2k, terra::crs(grid_vect))
  
  message("Creating raster template for year ", year)
  
  # Raster template covering the grid extent
  r_template <- terra::rast(
    terra::ext(grid_vect),
    resolution = raster_res_m,
    crs = terra::crs(grid_vect)
  )
  
  message("Rasterizing Natura2000 for year ", year)
  
  # Rasterize Natura2000 polygons:
  # cells touched/covered by Natura2000 get value 1
  
  
  r_n2k <- terra::rasterize(
    n2k, 
    r_template,
    field = 1,
    background = 0, 
    touches = TRUE # contact is 1. As long as a raster cell is touched by N2K polygon, it is denoted a 1.
  )

  message("Extracting Natura2000 raster values by grid for year ", year)
  
  # Extract mean value inside each grid cell
  # If raster is 0/1, mean is roughly the proportion of raster cells covered by N2K, this is to get n2k_raw_rat
  
  ext <- terra::extract(
    r_n2k,
    grid_vect,
    fun = mean,
    na.rm = TRUE
  )
  
  # terra::extract returns ID plus value column
  names(ext)[2] <- "n2k_raw_raster_mean"
  
  out <- grid_sf |>
    st_drop_geometry() |>
    select(all_of(id_col), all_of(denom_col)) |>
    mutate(.terra_ID = row_number()) |>
    left_join(ext, by = c(".terra_ID" = "ID")) |>
    mutate(
      year = as.integer(year),
      n2k_raw_rat = ifelse(
        is.na(n2k_raw_raster_mean),
        0,
        n2k_raw_raster_mean
      ),
      # size control
      n2k_raw_rat = pmin(pmax(n2k_raw_rat,0),1),
      n2k_km2_approx = n2k_raw_rat * .data[[denom_col]]
    ) |>
    select(
      all_of(id_col),
      all_of(denom_col),
      year,
      n2k_km2_approx,
      n2k_raw_rat
    )
  
  out
}

# And then for multiple years, run automatically
calc_n2k_raw_all_years_raster <- function(grid_sf,
                                          natura_paths,
                                          denom_col = "A_valid_km2",
                                          id_col = "grid_id",
                                          raster_res_m = 100){
   purrr::map_dfr(names(natura_paths), function(yr){
     message("==================== Year ", yr, "========================")
     
     calc_n2k_raw_one_year_raster(
       grid_sf = grid_sf,
       natura_path = natura_paths[[yr]],
       year = as.integer(yr),
       denom_col = denom_col,
       id_col = id_col,
       raster_res_m = raster_res_m
     )
     })
}

# 4) Run the designed code above ----------------------------------
# run through 2016-2024, then copied to 2025

n2k_raw_yearly <- calc_n2k_raw_all_years_raster(
  grid_sf = grid_use,
  natura_paths = n2k_paths_real,
  denom_col = "A_valid_km2",
  id_col = "grid_id",
  raster_res_m = 100
) # now it is much more faster than using raw union() and intersection()
# However, it will still take a long time. Several hours is possible.

n2k_raw_yearly <- bind_rows(
  n2k_raw_yearly,
  n2k_raw_yearly |>
    filter(year == 2024) |>
    mutate(year = 2025)
)

saveRDS(n2k_raw_yearly, paste0("data/interim/n2k_raw_yearly_", TAG_COUNTRY, "_100m_", TAG_TIME, ".rds"))


# 5) Gaussian filtering weight related definitions --------------------------------------
# This is manually set, the same number of TAG_RESOLUTION by METER
CELL_M <- 20000 # 5000 for 5km grid

# radius and rho (neighborhood; smooth scale) are assigned here kinda arbitrarily

make_gaussian_weight_table <- function(grid_sf,
                                       cell_m,
                                       rho_mult = 1,
                                       radius_mult = 3,
                                       id_col = "grid_id") {
  stopifnot(inherits(grid_sf, "sf"))
  stopifnot(id_col %in% names(grid_sf))
  
  rho_m <- rho_mult * cell_m
  radius_m <- radius_mult * rho_m
  
  message("Gaussian bandwidth rho_m = ", rho_m, " m")
  message("Search radius radius_m = ", radius_m, " m")
  
  # Use grid centroids for distances
  cent <- st_centroid(grid_sf)
  
  # Find neighbours within search radius
  message("Finding neighbours within radius...")
  nb <- st_is_within_distance(cent, cent, dist = radius_m)
  
  ids <- grid_sf[[id_col]]
  
  weight_list <- vector("list", length(nb))
  
  message("Computing Gaussian weights...")
  
  for (i in seq_along(nb)) {
    idx <- nb[[i]]
    
    d <- as.numeric(st_distance(cent[i, ], cent[idx, ], by_element = FALSE))
    
    w_raw <- exp(-(d^2) / (2 * rho_m^2)) # gaussian kernel
    
    # Row-standardisation: weights for each focal grid sum to 1
    w <- w_raw / sum(w_raw)
    
    weight_list[[i]] <- tibble(
      grid_id = ids[i],
      neighbour_id = ids[idx],
      distance_m = d,
      weight = w
    )
  }
  
  bind_rows(weight_list) |>
    mutate(
      cell_m = cell_m,
      rho_m = rho_m,
      radius_m = radius_m,
      rho_mult = rho_mult,
      radius_mult = radius_mult
    )
}

# 6) Running Gaussian weight table ----------------------------------------
gaussian_weights <- make_gaussian_weight_table(
  grid_sf = grid_use,
  cell_m = CELL_M,
  rho_mult = 1,
  radius_mult = 3,
  id_col = "grid_id"
) # these weights are only related to the grid definition
# it will be saved in the interim for the final calculation, the calculation of the filtered 
# n2k ratio

saveRDS(
  gaussian_weights,
  paste0("data/interim/gaussian_weights_", TAG_COUNTRY, "_", TAG_RESOLUTION, "_rho1_radius3.rds")
)

# 7) Gaussian filtering definition ------------------------------
apply_gaussian_filter_to_yearly_covariate <- function(raw_yearly,
                                                      gaussian_weights,
                                                      value_col = "n2k_raw_rat",
                                                      id_col = "grid_id",
                                                      year_col = "year",
                                                      out_col = "n2k_gauss_rat") {

  years <- sort(unique(raw_yearly[[year_col]]))
  
  map_dfr(years, function(yr) {
    message("Applying Gaussian filtering for year ", yr)
    
    x_year <- raw_yearly |>
      filter(.data[[year_col]] == yr) |>
      select(
        neighbour_id = all_of(id_col),
        value = all_of(value_col)
      )
    
    gaussian_weights |>
      select(grid_id, neighbour_id, weight, rho_m, radius_m, cell_m) |>
      left_join(x_year, by = "neighbour_id") |>
      group_by(grid_id, rho_m, radius_m, cell_m) |>
      summarise(
        "{out_col}" := ifelse(
          all(is.na(value)),
          NA_real_,
          sum(weight * value, na.rm = TRUE) / sum(weight[!is.na(value)])
        ),
        .groups = "drop"
      ) |>
      mutate(year = yr)
  })
}

n2k_filtered_yearly <- apply_gaussian_filter_to_yearly_covariate(
  raw_yearly = n2k_raw_yearly,
  gaussian_weights = gaussian_weights,
  value_col = "n2k_raw_rat",
  id_col = "grid_id",
  year_col = "year",
  out_col = "n2k_gauss_rat"
)

saveRDS(
  n2k_filtered_yearly,
  paste0("data/interim/n2k_filtered_yearly_", TAG_COUNTRY, "_", TAG_RESOLUTION, "_rho1_radius3_", TAG_TIME, ".rds")
)

n2k_covariates_yearly <- n2k_raw_yearly |>
  left_join(
    n2k_filtered_yearly |>
      select(year, grid_id, n2k_gauss_rat, rho_m, radius_m, cell_m),
    by = c("year", "grid_id")
  )


n2k_covariates_yearly <- n2k_covariates_yearly |>
  mutate(
    n2k_raw_log = log1p(n2k_raw_rat),
    n2k_gauss_log = log1p(n2k_gauss_rat)
  )


saveRDS(
  n2k_covariates_yearly,
  paste0("data/interim/n2k_covariates_yearly_", TAG_COUNTRY, "_", TAG_RESOLUTION, "_rho1_radius3_", TAG_TIME, ".rds")
)

# 8) Join the n2k related covariates into model_df -----------------------------
# Load the latest model_df first
# add n2k related info and then save it 
# PAY ATTENTION TO THE USED KERNEL PARAMETERS

model_df <- readRDS(file.path(grid_path, "model_df_pop_and_road.rds"))
model_df2 <- model_df |>
  left_join(
    n2k_covariates_yearly |>
      select(
        grid_id,
        year,
        n2k_km2_approx,
        n2k_raw_rat,
        n2k_gauss_rat,
        n2k_raw_log, 
        n2k_gauss_log,
        #rho_m, 
        #radius_m # these two are probably not really necessary
      ),
    by = c("grid_id", "year")
  )

#summary(model_df2$n2k_raw_rat)
#summary(model_df2$n2k_gauss_rat)

#table(model_df2$year, is.na(model_df2$n2k_gauss_rat))

saveRDS(
  model_df2,
  paste0("data/processed/grid_and_counts/",TAG_COUNTRY,"/",TAG_RESOLUTION,"/",TAG_TIME,"/model_df_with_n2k_pop_road", TAG_COUNTRY, "_", TAG_RESOLUTION, "_", TAG_TIME, ".rds")
)

# The end
message("N2k is now involved in the saved dataset.")
