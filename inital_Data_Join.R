library(tidyverse)
library(sf)

busStops <- st_read("Sun_Tran_Bus_Stops_-_Open_Data.geojson")

# Need other shape files, right now only geometry
foodAccess <- read_sf("AZ_2019FoodAccess_Tracts") %>% 
  filter(County == "Pima County")

#Set so same CRS - WGS 84
st_geometry(foodAccess) <- st_transform(st_geometry(foodAccess), 4326)

combined <- busStops %>% 
  st_join(foodAccess, join=st_within)

st_write(combined, "busStopsWithCensusData.geojson")


