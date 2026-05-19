# ==============================================================================
# OSM POI PREPROCESSING AND POSITIONAL ACCURACY ASSESSMENT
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

distance_threshold <- 100
name_threshold <- 0.70

distance_threshold_hospital <- 175
name_threshold_hospital <- 0.50

distance_threshold_supermarkets <- 75
name_threshold_supermarkets <- 0.70

crs_wgs84 <- 4326
crs_metric <- 3035 # Germany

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

split_by_fclass <- function(x) {
  list(
    schools = filter(x, fclass == "school"),
    supermarkets = filter(x, fclass == "supermarket"),
    hospitals = filter(x, fclass == "hospital")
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

# ==============================================================================
# 3. PREPROCESS OSM POI DATA
# ==============================================================================

poi_points_all <- ls(pattern = "_regbez_poi$") %>%
  mget(envir = .GlobalEnv) %>%
  subset_and_stack(suffix_to_remove = "_regbez_poi$") %>%
  add_lon_lat()

poi_polys_all <- ls(pattern = "_regbez_poi_poly$") %>%
  mget(envir = .GlobalEnv) %>%
  subset_and_stack(suffix_to_remove = "_regbez_poi_poly$") %>%
  add_lon_lat()

poi_points_split <- split_by_fclass(poi_points_all)
poi_polys_split <- split_by_fclass(poi_polys_all)

schools_osm <- bind_rows(
  poi_points_split$schools,
  poi_polys_split$schools
)

supermarkets_osm <- bind_rows(
  poi_points_split$supermarkets,
  poi_polys_split$supermarkets
)

hospitals_osm <- bind_rows(
  poi_points_split$hospitals,
  poi_polys_split$hospitals
)

rm(
  poi_points_all,
  poi_polys_all,
  poi_points_split,
  poi_polys_split
)

# ==============================================================================
# ==============================================================================
# ==============================================================================

# 2. SCHOOLS

# ==============================================================================
# ==============================================================================
# ==============================================================================

# ==============================================================================
# 2.1 MATCH OFFICIAL SCHOOLS TO OSM SCHOOLS BY NAME SIMILARITY AND/OR DISTANCE
# ==============================================================================

schools_de <- schools_de %>%
  prepare_reference_data(name_col = name_de, prefix = "de")

schools_osm <- schools_osm %>%
  prepare_reference_data(name_col = name_osm, prefix = "osm")

de_sf <- make_point_sf(
  schools_de,
  lon_col = "de_lon",
  lat_col = "de_lat"
)

osm_sf <- make_point_sf(
  schools_osm,
  lon_col = "osm_lon",
  lat_col = "osm_lat"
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

matches_all <- matches_all %>%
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
      n_osm_matches == 1 ~ "single_match",   # calculate if OSM covers several buidings of a single school
      n_osm_matches > 1 ~ "multiple_osm_matches"
    )
  ) %>%
  ungroup()

matches_best <- matches_all %>%
  group_by(de_index) %>%
  slice_min(distance_m, n = 1, with_ties = FALSE) %>%
  ungroup()

# ==============================================================================
# 2.2 POSITIONAL ACCURACY ASSESSMENT: NSSDA STANDARD
# ==============================================================================

de_metric <- matches_best %>%
  st_as_sf(coords = c("de_lon", "de_lat"), crs = crs_wgs84, remove = FALSE) %>%
  st_transform(crs_metric)

osm_metric <- matches_best %>%
  st_as_sf(coords = c("osm_lon", "osm_lat"), crs = crs_wgs84, remove = FALSE) %>%
  st_transform(crs_metric)

de_coords_metric <- st_coordinates(de_metric)
osm_coords_metric <- st_coordinates(osm_metric)

matches_best <- matches_best %>%
  mutate(
    de_x_m = de_coords_metric[, 1],
    de_y_m = de_coords_metric[, 2],
    osm_x_m = osm_coords_metric[, 1],
    osm_y_m = osm_coords_metric[, 2],
    dx_m = osm_x_m - de_x_m, # distance difference in x
    dy_m = osm_y_m - de_y_m, # distance difference in y 
    dx_m_sqrd = dx_m^2,
    dy_m_sqrd = dy_m^2,
    diff_squared = dx_m_sqrd + dy_m_sqrd
  )

accuracy_stats <- matches_best %>%
  summarise(
    n_matches = n(),
    
    mean_dx_m = mean(dx_m, na.rm = TRUE), # mean level of distance difference in x
    mean_dy_m = mean(dy_m, na.rm = TRUE), # mean level of distance difference in y
    
    sd_dx_m = sd(dx_m, na.rm = TRUE), # sd of distance difference in x
    sd_dy_m = sd(dy_m, na.rm = TRUE), # sd of distance difference in y
    
    rmse_x = sqrt(mean(dx_m_sqrd, na.rm = TRUE)),
    rmse_y = sqrt(mean(dy_m_sqrd, na.rm = TRUE)),
    
    rmse_overall = sqrt(mean(diff_squared, na.rm = TRUE)),
    
    nssda_equal_variance_95 = 2.4477 * rmse_overall,
    nssda_unequal_variance_95 = 2.4477 * 0.5 * (rmse_x + rmse_y)
  )

print(accuracy_stats)

# ==============================================================================
# 2.3 BIAS TEST: EMAS STANDARD
# ==============================================================================

t_test_dx <- t.test(matches_best$dx_m)
t_test_dy <- t.test(matches_best$dy_m)

print(t_test_dx)
print(t_test_dy)

#  variance diagnostics ???? 
# varTest(matches_best$dx_m, sigma.squared = var(matches_best$dx_m, na.rm = TRUE))
# varTest(matches_best$dy_m, sigma.squared = var(matches_best$dy_m, na.rm = TRUE))


# ==============================================================================
# ==============================================================================
# ==============================================================================

# 3. HOSPITALS

# ==============================================================================
# ==============================================================================
# ==============================================================================

# ==============================================================================
# 3.1 MATCH OFFICIAL HOSPITALS TO OSM HOSPITALS BY NAME SIMILARITY AND/OR DISTANCE
# ==============================================================================

hospitals_de <- hospitals_de %>%
  prepare_reference_data(name_col = name_de, prefix = "de")

hospitals_osm <- hospitals_osm %>%
  prepare_reference_data(name_col = name_osm, prefix = "osm")

de_sf <- make_point_sf(
  hospitals_de,
  lon_col = "de_lon",
  lat_col = "de_lat"
)

osm_sf <- make_point_sf(
  hospitals_osm,
  lon_col = "osm_lon",
  lat_col = "osm_lat"
)

de_m <- st_transform(de_sf, crs_metric)
osm_m <- st_transform(osm_sf, crs_metric)

candidate_list <- st_is_within_distance(
  de_m,
  osm_m,
  dist = distance_threshold_hospital
)

matches_all_hospitals <- map_dfr(seq_along(candidate_list), function(i) {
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

matches_all_hospitals <- matches_all_hospitals %>%
  mutate(
    name_similarity = if_else(
      is.na(de_name_std) | is.na(osm_name_std),
      NA_real_,
      1 - stringdist(de_name_std, osm_name_std, method = "jw")
    )
  ) %>%
  filter(
    distance_m <= distance_threshold_hospital,
    name_similarity >= name_threshold_hospital | is.na(name_similarity)
  ) %>%
  group_by(de_index) %>%
  mutate(
    n_osm_matches = n(),
    match_type = case_when(
      n_osm_matches == 1 ~ "single_match",
      n_osm_matches > 1 ~ "multiple_osm_matches"
    )
  ) %>%
  ungroup()

matches_best_hospitals <- matches_all_hospitals %>%
  group_by(de_index) %>%
  slice_min(distance_m, n = 1, with_ties = FALSE) %>%
  ungroup()

# ==============================================================================
# 3.2 POSITIONAL ACCURACY ASSESSMENT: NSSDA STANDARD
# ==============================================================================

de_metric <- matches_best_hospitals %>%
  st_as_sf(coords = c("de_lon", "de_lat"), crs = crs_wgs84, remove = FALSE) %>%
  st_transform(crs_metric)

osm_metric <- matches_best_hospitals %>%
  st_as_sf(coords = c("osm_lon", "osm_lat"), crs = crs_wgs84, remove = FALSE) %>%
  st_transform(crs_metric)

de_coords_metric <- st_coordinates(de_metric)
osm_coords_metric <- st_coordinates(osm_metric)

matches_best_hospitals <- matches_best_hospitals %>%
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

accuracy_stats_hospitals <- matches_best_hospitals %>%
  summarise(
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

print(accuracy_stats_hospitals)

# ==============================================================================
# 3.3 BIAS TEST: EMAS STANDARD
# ==============================================================================

t_test_dx_hospitals <- t.test(matches_best_hospitals$dx_m)
t_test_dy_hospitals <- t.test(matches_best_hospitals$dy_m)

print(t_test_dx_hospitals)
print(t_test_dy_hospitals)

# ==============================================================================
# ==============================================================================
# ==============================================================================

# 4. SUPERMARKETS 

# ==============================================================================
# ==============================================================================
# ==============================================================================

# ======================================================================================
# 4.1 MATCH OFFICIAL SUPERMARKETS TO OSM SUPERMARKETS BY NAME SIMILARITY AND/OR DISTANCE
# ======================================================================================

supermarkets_de <- supermarkets_de %>%
  prepare_reference_data(name_col = name_de, prefix = "de")

supermarkets_osm <- supermarkets_osm %>%
  prepare_reference_data(name_col = name_osm, prefix = "osm")

de_sf <- make_point_sf(
  supermarkets_de,
  lon_col = "de_lon",
  lat_col = "de_lat"
)

osm_sf <- make_point_sf(
  supermarkets_osm,
  lon_col = "osm_lon",
  lat_col = "osm_lat"
)

de_m <- st_transform(de_sf, crs_metric)
osm_m <- st_transform(osm_sf, crs_metric)

candidate_list <- st_is_within_distance(
  de_m,
  osm_m,
  dist = distance_threshold_supermarkets
)

matches_all_supermarkets <- map_dfr(seq_along(candidate_list), function(i) {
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

matches_all_supermarkets <- matches_all_supermarkets %>%
  mutate(
    name_similarity = if_else(
      is.na(de_name_std) | is.na(osm_name_std),
      NA_real_,
      1 - stringdist(de_name_std, osm_name_std, method = "jw")
    )
  ) %>%
  filter(
    distance_m <= distance_threshold_supermarkets,
    name_similarity >= name_threshold_supermarkets | is.na(name_similarity)
  ) %>%
  group_by(de_index) %>%
  mutate(
    n_osm_matches = n(),
    match_type = case_when(
      n_osm_matches == 1 ~ "single_match",
      n_osm_matches > 1 ~ "multiple_osm_matches"
    )
  ) %>%
  ungroup()

matches_best_supermarkets <- matches_all_supermarkets %>%
  group_by(de_index) %>%
  slice_min(distance_m, n = 1, with_ties = FALSE) %>%
  ungroup()

# ==============================================================================
# 4.3 POSITIONAL ACCURACY ASSESSMENT: NSSDA STANDARD
# ==============================================================================

de_metric <- matches_best_supermarkets %>%
  st_as_sf(coords = c("de_lon", "de_lat"), crs = crs_wgs84, remove = FALSE) %>%
  st_transform(crs_metric)

osm_metric <- matches_best_supermarkets %>%
  st_as_sf(coords = c("osm_lon", "osm_lat"), crs = crs_wgs84, remove = FALSE) %>%
  st_transform(crs_metric)

de_coords_metric <- st_coordinates(de_metric)
osm_coords_metric <- st_coordinates(osm_metric)

matches_best_supermarkets <- matches_best_supermarkets %>%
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

accuracy_stats_supermarkets <- matches_best_supermarkets %>%
  summarise(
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

print(accuracy_stats_supermarkets)

# ==============================================================================
# 4.3 BIAS TEST: EMAS STANDARD
# ==============================================================================

t_test_dx_supermarkets <- t.test(matches_best_supermarkets$dx_m)
t_test_dy_supermarkets <- t.test(matches_best_supermarkets$dy_m)

print(t_test_dx_supermarkets)
print(t_test_dy_supermarkets)


# ==============================================================================
# 5. COMPARE POSITIONAL ACCURACY METRICS ACROSS POI TYPES
# ==============================================================================

accuracy_comparison <- bind_rows(
  
  accuracy_stats %>%
    mutate(poi_type = "Schools"),
  
  accuracy_stats_hospitals %>%
    mutate(poi_type = "Hospitals"),
  
  accuracy_stats_supermarkets %>%
    mutate(poi_type = "Supermarkets")
  
) %>%
  
  select(
    poi_type,
    n_matches,
    
    mean_dx_m,
    mean_dy_m,
    
    sd_dx_m,
    sd_dy_m,
    
    # rmse_x,
    # rmse_y,
    # 
    # rmse_overall,
    
    nssda_equal_variance_95,
    nssda_unequal_variance_95
  ) %>%
  
  mutate(
    across(
      where(is.numeric),
      ~ round(.x, 3)
    )
  )

print(accuracy_comparison)


