library(tidyverse)
library(sf)

# Revised version of inital_Data_Join.R
#   busStopsWithCensusData_v2.geojson - one row per stop (2,257), tract variables attached
#   pimaTractsWithStops.geojson       - one row per Pima tract (241), stop counts with 0s
# st_write will not overwrite, delete the two outputs before re-running

busStops <- st_read("Sun_Tran_Bus_Stops_-_Open_Data.geojson")

# Pima tracts by FIPS code (04019) instead of County name
# 6 tracts have County = NA (98xx tracts with no population, none in Pima)
foodAccess <- read_sf("AZ_2019FoodAccess_Tracts") %>%
  filter(str_sub(ACS12_ID, 1, 5) == "04019")
stopifnot(nrow(foodAccess) == 241, !anyDuplicated(busStops$StopId))

# Atlas numbers are stored as text with "NULL" for missing, change to numeric NA
id_cols <- c("NAMELSAD10", "ACS12_ID", "State", "County")
text_cols <- foodAccess %>%
  st_drop_geometry() %>%
  select(where(is.character), -all_of(id_cols)) %>%
  names()
na_before <- foodAccess %>%
  st_drop_geometry() %>%
  select(all_of(text_cols)) %>%
  map_int(~ sum(is.na(.x) | .x %in% "NULL"))
foodAccess <- foodAccess %>%
  mutate(across(all_of(text_cols), ~ suppressWarnings(as.numeric(na_if(.x, "NULL")))))
na_after <- foodAccess %>%
  st_drop_geometry() %>%
  select(all_of(text_cols)) %>%
  map_int(~ sum(is.na(.x)))
stopifnot(identical(na_before, na_after))

#Set so same CRS - WGS 84, same join as inital_Data_Join.R
combined <- busStops %>%
  st_join(st_transform(foodAccess, 4326), join = st_within)

# Every stop should get exactly one tract
stopifnot(nrow(combined) == nrow(busStops), !anyNA(combined$ACS12_ID))

# Stop-level file only covers the 194 tracts with stops
# Count stops back onto all 241 tracts and fill 0s
# Bicycle = 1 marks stops served only by Sun Shuttle (portal metadata)
stop_counts <- combined %>%
  st_drop_geometry() %>%
  group_by(ACS12_ID) %>%
  summarise(n_stops = n(),
            n_stops_fixed = sum(Bicycle == 0))
tractsOut <- foodAccess %>%
  left_join(stop_counts, by = "ACS12_ID") %>%
  mutate(across(c(n_stops, n_stops_fixed), ~ replace_na(.x, 0L)))
stopifnot(nrow(tractsOut) == 241, sum(tractsOut$n_stops) == nrow(busStops))

# Tract file stays in the shapefile's CRS (NAD83 / Arizona Central, ft)
st_write(combined, "busStopsWithCensusData_v2.geojson")
st_write(tractsOut, "pimaTractsWithStops.geojson")
