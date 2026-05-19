# ==============================================================================
# OSM POI PREPROCESSING AND POSITIONAL ACCURACY ASSESSMENT
# Points vs polygon centroids assessed independently
# ==============================================================================

library(sf)
library(dplyr)
library(purrr) 
library(stringr)
library(stringdist)
library(tibble)
library(EnvStats) 

options(scipen = 999)
# ==============================================================================
# 1. SET UP AND READ IN DATA
# ==============================================================================

data_dir <- "/Users/dariadementeva/Desktop/OSM_Raw_Data"

poi_classes <- c("school", "supermarket", "hospital")

thresholds <- tibble(
  fclass = c("school", "hospital", "supermarket"),
  distance_threshold = c(100, 175, 75),
  name_threshold = c(0.70, 0.50, 0.70)
)

crs_wgs84 <- 4326
crs_metric <- 3035

name_de <- "name"
name_osm <- "name"

load(file.path(data_dir, "OSM_raw_POI_data.RData"))
load(file.path(data_dir, "POI_Bund_data.RData"))

# ==============================================================================
# 2. HELPERS
# ==============================================================================

standardize_name <- function(x) {
  x %>%
    str_to_lower() %>%
    str_trim() %>%
    str_replace_all("[[:punct:]]+", " ") %>%
    str_replace_all("\\s+", "_") %>%
    str_replace_all("^_|_$", "")
}

subset_poi <- function(x, keep = poi_classes) {
  x %>%
    filter(fclass %in% keep)
}

subset_and_stack <- function(poi_list, suffix_to_remove, keep = poi_classes) {
  poi_list %>%
    imap(function(x, nm) {
      x %>%
        subset_poi(keep = keep) %>%
        mutate(region = str_remove(nm, suffix_to_remove))
    }) %>%
    bind_rows()
}

add_lon_lat <- function(x, crs_out = crs_wgs84) {
  x_wgs84 <- x %>%
    st_transform(crs_out)
  
  coords <- x_wgs84 %>%
    st_centroid() %>%
    st_coordinates()
  
  x %>%
    mutate(
      lon = coords[, 1],
      lat = coords[, 2]
    )
}

prepare_reference_data <- function(x, name_col, prefix) {
  coords <- x %>%
    st_centroid() %>%
    st_coordinates()
  
  x %>%
    mutate(
      lon = as.numeric(coords[, 1]),
      lat = as.numeric(coords[, 2]),
      name_std = standardize_name(.data[[name_col]]),
      "{prefix}_lon" := lon,
      "{prefix}_lat" := lat
    )
}

make_point_sf <- function(x, lon_col, lat_col, crs = crs_wgs84) {
  st_as_sf(
    st_drop_geometry(x),
    coords = c(lon_col, lat_col),
    crs = crs,
    remove = FALSE
  )
}

get_thresholds <- function(poi_type) {
  thresholds %>%
    filter(fclass == poi_type)
}

# ==============================================================================
# 3. CORE MATCHING FUNCTION
# ==============================================================================

match_poi <- function(
    de_data,
    osm_data,
    poi_type,
    name_de = "name",
    name_osm = "name",
    crs_wgs84 = 4326,
    crs_metric = 3035
) {
  
  th <- get_thresholds(poi_type)
  
  distance_threshold <- th$distance_threshold
  name_threshold <- th$name_threshold
  
  de_prepared <- de_data %>%
    prepare_reference_data(name_col = name_de, prefix = "de")
  
  osm_prepared <- osm_data %>%
    prepare_reference_data(name_col = name_osm, prefix = "osm")
  
  de_sf <- make_point_sf(
    de_prepared,
    lon_col = "de_lon",
    lat_col = "de_lat",
    crs = crs_wgs84
  )
  
  osm_sf <- make_point_sf(
    osm_prepared,
    lon_col = "osm_lon",
    lat_col = "osm_lat",
    crs = crs_wgs84
  )
  
  de_m <- st_transform(de_sf, crs_metric)
  osm_m <- st_transform(osm_sf, crs_metric)
  
  candidate_list <- st_is_within_distance(
    de_m,
    osm_m,
    dist = distance_threshold
  )
  
  matches_all <- map_dfr(seq_along(candidate_list), function(i) {
    osm_ids <- candidate_list[[i]]
    
    if (length(osm_ids) == 0) {
      return(NULL)
    }
    
    tibble(
      de_index = i,
      osm_index = osm_ids,
      distance_m = as.numeric(
        st_distance(
          de_m$geometry[i],
          osm_m$geometry[osm_ids],
          by_element = FALSE
        )
      ),
      de_name = de_m[[name_de]][i],
      osm_name = osm_m[[name_osm]][osm_ids],
      de_name_std = de_m$name_std[i],
      osm_name_std = osm_m$name_std[osm_ids],
      de_lon = de_m$de_lon[i],
      de_lat = de_m$de_lat[i],
      osm_lon = osm_m$osm_lon[osm_ids],
      osm_lat = osm_m$osm_lat[osm_ids]
    )
  })
  
  if (nrow(matches_all) == 0) {
    return(tibble())
  }
  
  matches_best <- matches_all %>%
    mutate(
      name_similarity = if_else(
        is.na(de_name_std) | is.na(osm_name_std),
        NA_real_,
        1 - stringdist(de_name_std, osm_name_std, method = "jw")
      )
    ) %>%
    filter(
      distance_m <= distance_threshold,
      name_similarity >= name_threshold | is.na(name_similarity)
    ) %>%
    group_by(de_index) %>%
    mutate(
      n_osm_matches = n(),
      match_type = case_when(
        n_osm_matches == 1 ~ "single_match",
        n_osm_matches > 1 ~ "multiple_osm_matches"
      )
    ) %>%
    ungroup() %>%
    group_by(de_index) %>%
    slice_min(distance_m, n = 1, with_ties = FALSE) %>%
    ungroup()
  
  matches_best
}

# ==============================================================================
# 4. POSITIONAL ACCURACY FUNCTION
# ==============================================================================

calculate_accuracy <- function(matches_best, poi_type, osm_geometry_type) {
  
  if (nrow(matches_best) == 0) {
    return(tibble(
      poi_type = poi_type,
      osm_geometry_type = osm_geometry_type,
      n_matches = 0
    ))
  }
  
  de_metric <- matches_best %>%
    st_as_sf(coords = c("de_lon", "de_lat"), crs = crs_wgs84, remove = FALSE) %>%
    st_transform(crs_metric)
  
  osm_metric <- matches_best %>%
    st_as_sf(coords = c("osm_lon", "osm_lat"), crs = crs_wgs84, remove = FALSE) %>%
    st_transform(crs_metric)
  
  de_coords_metric <- st_coordinates(de_metric)
  osm_coords_metric <- st_coordinates(osm_metric)
  
  matches_accuracy <- matches_best %>%
    mutate(
      de_x_m = de_coords_metric[, 1],
      de_y_m = de_coords_metric[, 2],
      osm_x_m = osm_coords_metric[, 1],
      osm_y_m = osm_coords_metric[, 2],
      dx_m = osm_x_m - de_x_m,
      dy_m = osm_y_m - de_y_m,
      dx_m_sqrd = dx_m^2,
      dy_m_sqrd = dy_m^2,
      diff_squared = dx_m_sqrd + dy_m_sqrd
    )
  
  accuracy_stats <- matches_accuracy %>%
    summarise(
      poi_type = poi_type,
      osm_geometry_type = osm_geometry_type,
      n_matches = n(),
      
      mean_dx_m = mean(dx_m, na.rm = TRUE),
      mean_dy_m = mean(dy_m, na.rm = TRUE),
      
      sd_dx_m = sd(dx_m, na.rm = TRUE),
      sd_dy_m = sd(dy_m, na.rm = TRUE),
      
      rmse_x = sqrt(mean(dx_m_sqrd, na.rm = TRUE)),
      rmse_y = sqrt(mean(dy_m_sqrd, na.rm = TRUE)),
      rmse_overall = sqrt(mean(diff_squared, na.rm = TRUE)),
      
      nssda_equal_variance_95 = 2.4477 * rmse_overall,
      nssda_unequal_variance_95 = 2.4477 * 0.5 * (rmse_x + rmse_y)
    )
  
  accuracy_stats
}

# ==============================================================================
# 5. BIAS TEST FUNCTION
# ==============================================================================

calculate_bias_tests <- function(matches_best, poi_type, osm_geometry_type) {
  
  if (nrow(matches_best) == 0) {
    return(tibble(
      poi_type = poi_type,
      osm_geometry_type = osm_geometry_type,
      axis = c("dx_m", "dy_m"),
      estimate = NA_real_,
      p_value = NA_real_
    ))
  }
  
  de_metric <- matches_best %>%
    st_as_sf(coords = c("de_lon", "de_lat"), crs = crs_wgs84, remove = FALSE) %>%
    st_transform(crs_metric)
  
  osm_metric <- matches_best %>%
    st_as_sf(coords = c("osm_lon", "osm_lat"), crs = crs_wgs84, remove = FALSE) %>%
    st_transform(crs_metric)
  
  de_coords_metric <- st_coordinates(de_metric)
  osm_coords_metric <- st_coordinates(osm_metric)
  
  matches_accuracy <- matches_best %>%
    mutate(
      dx_m = osm_coords_metric[, 1] - de_coords_metric[, 1],
      dy_m = osm_coords_metric[, 2] - de_coords_metric[, 2]
    )
  
  t_dx <- t.test(matches_accuracy$dx_m)
  t_dy <- t.test(matches_accuracy$dy_m)
  
  tibble(
    poi_type = poi_type,
    osm_geometry_type = osm_geometry_type,
    axis = c("dx_m", "dy_m"),
    estimate = c(unname(t_dx$estimate), unname(t_dy$estimate)),
    statistic = c(unname(t_dx$statistic), unname(t_dy$statistic)),
    p_value = c(t_dx$p.value, t_dy$p.value),
    conf_low = c(t_dx$conf.int[1], t_dy$conf.int[1]),
    conf_high = c(t_dx$conf.int[2], t_dy$conf.int[2])
  )
}

# ==============================================================================
# 6. PREPROCESS OSM POINTS AND POLYGON CENTROIDS SEPARATELY
# ==============================================================================

poi_points_all <- ls(pattern = "_regbez_poi$") %>%
  mget(envir = .GlobalEnv) %>%
  subset_and_stack(suffix_to_remove = "_regbez_poi$") %>%
  add_lon_lat() %>%
  mutate(osm_geometry_type = "point")

poi_polys_all <- ls(pattern = "_regbez_poi_poly$") %>%
  mget(envir = .GlobalEnv) %>%
  subset_and_stack(suffix_to_remove = "_regbez_poi_poly$") %>%
  add_lon_lat() %>%
  mutate(osm_geometry_type = "polygon_centroid")

# Important:
# Do NOT bind point and polygon features together before accuracy assessment.

# ==============================================================================
# 7. DEFINE POI INPUTS
# ==============================================================================

poi_inputs <- list(
  school = list(
    de = schools_de,
    osm_points = poi_points_all %>% filter(fclass == "school"),
    osm_polys = poi_polys_all %>% filter(fclass == "school")
  ),
  hospital = list(
    de = hospitals_de,
    osm_points = poi_points_all %>% filter(fclass == "hospital"),
    osm_polys = poi_polys_all %>% filter(fclass == "hospital")
  ),
  supermarket = list(
    de = supermarkets_de,
    osm_points = poi_points_all %>% filter(fclass == "supermarket"),
    osm_polys = poi_polys_all %>% filter(fclass == "supermarket")
  )
)

# ==============================================================================
# 8. RUN PIPELINE FOR EACH POI AND EACH OSM GEOMETRY TYPE
# ==============================================================================

pipeline_results <- imap(poi_inputs, function(x, poi_type) {
  
  matches_points <- match_poi(
    de_data = x$de,
    osm_data = x$osm_points,
    poi_type = poi_type,
    name_de = name_de,
    name_osm = name_osm,
    crs_wgs84 = crs_wgs84,
    crs_metric = crs_metric
  )
  
  matches_polys <- match_poi(
    de_data = x$de,
    osm_data = x$osm_polys,
    poi_type = poi_type,
    name_de = name_de,
    name_osm = name_osm,
    crs_wgs84 = crs_wgs84,
    crs_metric = crs_metric
  )
  
  list(
    matches_points = matches_points,
    matches_polygon_centroids = matches_polys,
    
    accuracy_points = calculate_accuracy(
      matches_points,
      poi_type = poi_type,
      osm_geometry_type = "point"
    ),
    
    accuracy_polygon_centroids = calculate_accuracy(
      matches_polys,
      poi_type = poi_type,
      osm_geometry_type = "polygon_centroid"
    ),
    
    bias_points = calculate_bias_tests(
      matches_points,
      poi_type = poi_type,
      osm_geometry_type = "point"
    ),
    
    bias_polygon_centroids = calculate_bias_tests(
      matches_polys,
      poi_type = poi_type,
      osm_geometry_type = "polygon_centroid"
    )
  )
})

# ==============================================================================
# 9. COMBINE ACCURACY RESULTS
# ==============================================================================

accuracy_comparison_by_geometry <- pipeline_results %>%
  map_dfr(function(x) {
    bind_rows(
      x$accuracy_points,
      x$accuracy_polygon_centroids
    )
  }) %>%
  mutate(
    across(
      where(is.numeric),
      ~ round(.x, 3)
    )
  ) %>%
  select(
    poi_type,
    osm_geometry_type,
    n_matches,
    mean_dx_m,
    mean_dy_m,
    sd_dx_m,
    sd_dy_m,
    nssda_equal_variance_95,
    nssda_unequal_variance_95
  )

print(accuracy_comparison_by_geometry)

# ==============================================================================
# 10. COMBINE BIAS TEST RESULTS
# ==============================================================================

bias_tests_by_geometry <- pipeline_results %>%
  map_dfr(function(x) {
    bind_rows(
      x$bias_points,
      x$bias_polygon_centroids
    )
  }) %>%
  mutate(
    across(
      where(is.numeric),
      ~ round(.x, 5)
    )
  )

print(bias_tests_by_geometry)

