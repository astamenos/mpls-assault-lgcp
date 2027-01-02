# ----- Crime -----
# Loading the Minneapolis crime data
# The server caps records per request, so fetch the IDs first, then page.
base_url <- "https://services.arcgis.com/afSMGVsC7QlRK1kZ/arcgis/rest/services/Crime_Data/FeatureServer/0/query"
where <- paste(
  "Offense_Category LIKE '%Assault%' AND Offense LIKE '%Aggravated%'",
  "AND Occurred_Date >= DATE '2020-01-01' AND Occurred_Date < DATE '2023-01-01'"
)
ids <- jsonlite::fromJSON(paste0(
  base_url, "?where=", URLencode(where, reserved = TRUE), "&returnIdsOnly=true&f=json"
))$objectIds
stopifnot(length(ids) > 0)

crime_data <- split(ids, ceiling(seq_along(ids) / 200)) %>%
  lapply(function(chunk) {
    st_read(paste0(base_url, "?objectIds=", paste(chunk, collapse = ","),
                   "&outFields=*&f=geojson"), quiet = TRUE)
  }) %>%
  bind_rows()
stopifnot(nrow(crime_data) == length(ids))

# ----- Landscapes -----
# ----- OpenStreetMap fetch -----
# Public Overpass servers often time out. Alternate between two, wait between
# tries, and cache each result so a rerun skips what already succeeded.
osm_fetch <- function(query, name, tries = 6) {
  cache_file <- file.path('data', 'osm_cache', paste0(name, '_raw.rds'))
  if (file.exists(cache_file)) return(readRDS(cache_file))
  servers <- c("https://overpass-api.de/api/interpreter",
               "https://overpass.kumi.systems/api/interpreter")
  for (i in seq_len(tries)) {
    set_overpass_url(servers[(i - 1) %% length(servers) + 1])
    res <- tryCatch(osmdata_sf(query), error = function(e) {
      message(name, " attempt ", i, " failed: ", conditionMessage(e))
      NULL
    })
    if (!is.null(res)) {
      dir.create(dirname(cache_file), showWarnings = FALSE, recursive = TRUE)
      saveRDS(res, cache_file)
      return(res)
    }
    if (i < tries) Sys.sleep(30 * i)
  }
  stop("OpenStreetMap query failed after ", tries, " tries: ", name)
}

##----- Police Stations -----
# Get the bounding box for Minneapolis, MN
bbox_minneapolis <- getbb("Minneapolis, MN")

# Build an Overpass query for all OSM features tagged amenity=police
query_police <- opq(bbox_minneapolis, timeout = 180) %>%
  add_osm_feature(key = "amenity", value = "police")

# Download the results as sf
police_osm <- osm_fetch(query_police, "police")

# Extract point‐mapped stations, plus centroids of any polygons
police_pols <- police_osm$osm_polygons %>%
  st_transform(crs = crs_use) %>%
  mutate(geometry = geometry/1000)

# Get centroids for polygonal station footprints
police_cents <- st_centroid(police_pols$geometry)
police_pols <- police_pols %>%
  st_sf() %>% 
  select(osm_id, name) %>%
  st_set_geometry(police_cents) %>%
  st_buffer(
    dist         = 0.2,
    joinStyle    = "MITRE",
    endCapStyle  = "SQUARE"
  ) %>%
  st_set_crs(crs_use)


##----- Alcohol and transit (OSM) -----
# Point layers in km, same CRS convention as the rest of the pipeline.
# Polygons use their centroid. Cached in data/osm_cache/ so reruns do not depend
# on Overpass being up. Delete that folder to refresh.
osm_points_km <- function(bbox, key, value, cache_name) {
  cache_file <- file.path('data', 'osm_cache', paste0(cache_name, '.rds'))
  if (file.exists(cache_file)) return(readRDS(cache_file))

  res <- osm_fetch(add_osm_feature(opq(bbox, timeout = 180), key = key, value = value),
                   cache_name)
  to_km <- function(g) {
    g <- st_transform(st_geometry(g), crs_use)
    g <- g / 1000
    st_set_crs(g, crs_use)
  }

  pts   <- res$osm_points
  pols  <- res$osm_polygons
  geoms <- list()
  if (!is.null(pts) && nrow(pts) > 0 && key %in% names(pts)) {
    # Keep tagged nodes only. Untagged nodes are polygon vertices.
    geoms$pts <- to_km(pts[!is.na(pts[[key]]) & pts[[key]] %in% value, ])
  }
  if (!is.null(pols) && nrow(pols) > 0) {
    geoms$pols <- st_centroid(to_km(pols))
  }
  out <- if (length(geoms) == 0) st_sfc(crs = crs_use) else do.call(c, unname(geoms))

  dir.create(dirname(cache_file), showWarnings = FALSE, recursive = TRUE)
  saveRDS(out, cache_file)
  out
}

# Bars, pubs, nightclubs, and liquor stores
alcohol_sf <- c(
  osm_points_km(bbox_minneapolis, 'amenity', c('bar', 'pub', 'nightclub'), 'osm_bars'),
  osm_points_km(bbox_minneapolis, 'shop', 'alcohol', 'osm_liquor')
)

# Bus stops and rail stations (stands in for the Metro Transit GTFS stops)
transit_sf <- c(
  osm_points_km(bbox_minneapolis, 'highway', 'bus_stop', 'osm_bus_stops'),
  osm_points_km(bbox_minneapolis, 'railway', c('station', 'tram_stop'), 'osm_rail_stops')
)


##----- MPLS -----
# Loading Minneapolis neighborhood shapefile
MPLS <- st_read('data/Minneapolis_Neighborhoods/Minneapolis_Neighborhoods.shp')


# 
MPLS <- MPLS %>%
  st_transform(crs = crs_use) %>%
  mutate(geometry = geometry/1000)
city_poly <- st_union(MPLS)
st_crs(city_poly) <- crs_use

#xmin <- min(st_drop_geoometry(city_poly[,1]))
#ymin <- min(city_poly[,2])

#----- LODES (jobs by workplace tract) -----
# LODES7 uses 2010 census geography, matching the 2019 ACS tracts below.
# 2019 is pre-pandemic, so downtown jobs are likely overstated for 2020-2022.
lodes_url <- 'https://lehd.ces.census.gov/data/lodes/LODES7/mn/wac/mn_wac_S000_JT00_2019.csv.gz'
lodes_tract <- read_csv(
  lodes_url,
  col_types = cols_only(w_geocode = col_character(), C000 = col_double())
) %>%
  mutate(GEOID = substr(w_geocode, 1, 11)) %>%
  group_by(GEOID) %>%
  summarise(jobs = sum(C000), .groups = 'drop')

#----- ACS -----
my_acs <- get_acs(
  geography = "tract",
  variables = c(pop = "B01003_001", pov = "B17001_002",
                hu = "B25001_001", occ = "B25003_001", rent = "B25003_003"),
  output    = 'wide',
  state     = "MN",
  county    = "Hennepin",
  year      = 2019,
  geometry  = TRUE
) %>%
  left_join(lodes_tract, by = "GEOID") %>%
  st_transform(crs = crs_use) %>%
  mutate(
    area_km2   = as.numeric(st_area(geometry)) / 1e6,
    pop_dens   = popE / area_km2,
    pct_pov    = 100*povE/popE,
    pct_renter = if_else(occE > 0, 100*rentE/occE, NA_real_),
    jobs       = replace_na(jobs, 0),
    jobs_dens  = jobs / area_km2,
    # Housing share of housing units plus jobs: a land-use mix proxy
    res_share  = if_else(huE + jobs > 0, huE / (huE + jobs), NA_real_)
  ) %>%
  mutate(geometry = geometry/1000) %>%
  st_set_crs(crs_use) %>%  
  st_intersection(city_poly, .predicate = st_within) %>%
  # Tracts with no occupied units or no housing get the citywide median
  mutate(across(c(pct_renter, res_share), fill_median))

##----- Water -----
water_sf <- tigris::area_water(state = '27', county = '053') %>%
  st_transform(crs = crs_use) %>%
  mutate(geometry = geometry/1000) %>%
  st_set_crs(crs_use) %>%
  st_intersection(city_poly, .predicate = st_within) %>%
  mutate(cts = st_centroid(geometry)) %>%
  st_union()    

##----- Roads -----
roads_sf <- tigris::primary_secondary_roads(state = '27') %>%
  st_transform(crs = crs_use) %>%
  mutate(geometry = geometry/1000) %>%
  st_set_crs(crs_use) %>%
  st_intersection(city_poly, .predicate = st_within) %>%
  mutate(cts = st_centroid(geometry)) %>%
  st_union()

mainroads_sf <- tigris::primary_roads() %>%
  st_transform(crs = crs_use) %>%
  mutate(geometry = geometry/1000) %>%
  st_set_crs(crs_use) %>%
  st_intersection(city_poly, .predicate = st_within) %>%
  mutate(cts = st_centroid(geometry)) %>%
  st_union()

# ----- Crime -----
crime_data <- crime_data %>%
  mutate(
    occurred_datetime = as.POSIXct(Occurred_Date / 1000, origin = "1970-01-01", tz = "UTC"),
    occurred_date = format(occurred_datetime, "%Y-%m-%d"),
    period = paste0(format(occurred_datetime, "%Y"), "Q",
                  ceiling(as.integer(format(occurred_datetime, "%m")) / 3))) %>%
  filter(period %in% periods)

# Events are NIBRS aggravated assaults. The "Subset" rows only mark which of
# those cases are domestic, so they are a flag, not extra events.
domestic_cases <- crime_data %>%
  st_drop_geometry() %>%
  filter(grepl("^Domestic Aggravated", Offense)) %>%
  pull(Case_Number)

crime_data <- crime_data %>%
  filter(trimws(Offense_Category) == "Assault Offenses",
         trimws(Offense) == "Aggravated Assault") %>%
  mutate(Offense = if_else(Case_Number %in% domestic_cases,
                           "Domestic", "Non-Domestic"))

# Row counts by year at each step, to show where records drop out
count_years <- function(df, step) {
  n <- table(substr(df$occurred_date, 1, 4))
  message(step, ": ", paste(names(n), n, sep = "=", collapse = ", "))
}
count_years(crime_data, "aggravated assaults")
message("domestic cases without an aggravated row: ",
        sum(!domestic_cases %in% crime_data$Case_Number))

#
MPLS_crime_sf <- crime_data %>%
  mutate(
    period = factor(period, levels = levels(periods_fac)),
    call_type = trimws(gsub("~PD", "", gsub("\\s*\\([^\\)]+\\)", "", Problem_Initial))),
    Offense_Category = factor(Offense_Category),
    Offense = factor(Offense),
    Crime_Count_cat = case_when(
      Crime_Count == 1 ~ '1',
      Crime_Count > 1 & Crime_Count <= 4 ~ '1 - 4',
      Crime_Count > 4 ~ '4 +'
    )
  ) %>%
  filter(
    period %in% periods,
    Latitude != 0,
    Longitude != 0,
  ) %>%
  drop_na(Precinct, Ward) %>%
  select(Precinct, Ward, geometry, occurred_datetime, occurred_date, period, 
         Case_Number, Type, Offense_Category, Offense,
         Crime_Count, Crime_Count_cat, Problem_Initial, Problem_Final, call_type) %>%
  distinct() %>%
  st_transform(crs = crs_use) %>%
  mutate(geometry = geometry/1000,
         geometry_str = st_as_text(geometry)) %>%
  st_set_crs(crs_use)

# Deduplicate based on datetime and geometry
dup_datetime_geom <- MPLS_crime_sf %>%
  st_drop_geometry() %>%
  group_by(occurred_date, geometry_str) %>%
  filter(n_distinct(Offense) > 1) %>%
  ungroup() %>%
  distinct(occurred_datetime, occurred_date, geometry_str)

# Keep only Domestic where duplicated, and all others as-is
MPLS_crime_sf <- MPLS_crime_sf %>%
  anti_join(dup_datetime_geom, by = c("occurred_date", "geometry_str")) %>%
  bind_rows(
    MPLS_crime_sf %>%
      semi_join(dup_datetime_geom, by = c("occurred_date", "geometry_str")) %>%
      filter(Offense == "Domestic")
  ) %>%
  arrange(Precinct, Ward, geometry_str, period) %>%
  # One row per case. Repeats share status, time, and location.
  distinct(Case_Number, .keep_all = TRUE)


# Derive domestic_flag based on relevant call types
domestic_pattern <- str_c(domestic_terms, collapse = "|")

MPLS_crime_sf <- MPLS_crime_sf %>%
  rename(N=Crime_Count) %>%
  mutate(Y = if_else(Offense == 'Domestic', 1, 0),
         domestic_flag = if_else(
           str_detect(call_type, regex(domestic_pattern, ignore_case = TRUE)),
           1L, 0L
         ),
         other = 1 - domestic_flag,
         across(c(other, domestic_flag),
                ~ if_else(is.na(.x), median(.x, na.rm=TRUE), .x))
  ) %>%
  filter(N==1)

# Jitter points slightly
duplicated_pts <- MPLS_crime_sf %>%
  group_by(Precinct, Ward, geometry, period) %>%
  summarise(n = n()) %>%
  ungroup() %>%
  arrange(Precinct, Ward, geometry, period) %>%
  pivot_wider(names_from = period, values_from = n, values_fill = 0) %>%
  filter(if_any(all_of(periods), ~ . > 1)) %>%
  mutate(geometry_str = st_as_text(geometry)) %>%
  select(geometry, geometry_str) %>%
  mutate(coords = st_coordinates(geometry),
         coords_j = jitter(coords, d_jitt),
         x = coords[,'X'],
         y = coords[,'Y'],
         x_j = coords_j[,'X'],
         y_j = coords_j[,'Y']) %>%
  select(-coords, -coords_j) %>%
  st_drop_geometry()

# Only jitter non-unique locations
MPLS_crime_sf <- MPLS_crime_sf %>%
  mutate(coords = st_coordinates(MPLS_crime_sf),
         x = coords[,'X'],
         y = coords[,'Y']) %>%
  st_drop_geometry() %>%
  left_join(duplicated_pts) %>%
  mutate(x = if_else(is.na(x_j), x, x_j),
         y = if_else(is.na(y_j), y, y_j)) %>%
  st_as_sf(coords = c('x', 'y'), crs = st_crs(MPLS_crime_sf)) %>%
  select(-x_j, -y_j) %>%
  filter(N==1) %>%
  st_set_crs(crs_use)

# Yearly data summary of assaults
crime_summ <- st_drop_geometry(MPLS_crime_sf) %>% 
  group_by(period, Offense) %>% 
  summarise(N = sum(Y),
            across(c(domestic_flag, other), ~mean(.x, na.rm = TRUE)))

#----- Window -----
# Create window using shapefile boundaries
window <- as.owin(city_poly)
window_sf <- st_as_sf(window)
st_crs(window_sf) <- st_crs(my_acs)

# Remove bodies of water from window
window_sf <- st_difference(window_sf, water_sf)
window <- as.owin(window_sf)

# Remove points outside of window
MPLS_crime_sf <- MPLS_crime_sf %>%
  st_filter(window_sf) 
MPLS_crime_sf <- st_join(
    MPLS_crime_sf,
    my_acs,
    join = st_within,
    left = TRUE
  ) %>%
  drop_na(pop_dens)

# Remove geometry to create CSV
MPLS_crime <- MPLS_crime_sf %>%
  mutate(x = coords[,'X'],
         y = coords[,'Y']) %>%
  st_drop_geometry() %>%
  select(-coords) 

MPLS_crime <- distinct(MPLS_crime, Case_Number, .keep_all = TRUE)
count_years(MPLS_crime, "final")

# Write to CSV
write_csv(MPLS_crime, 'data/MPLS_crime.csv')
