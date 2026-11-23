library(tidyverse)
library(sf)
library(spatstat)
library(spmodel)

data <- st_read("busStopsWithCensusData_v2.geojson")

busAmmenities <- data %>% 
  filter(Bicycle == 0) %>% 
  mutate(overallScore = rowSums(across(Bench:Bicycle), na.rm = TRUE))

ggplot()+
  geom_sf(data=busAmmenities, aes(color=overallScore))+
  scale_color_viridis_c()

# Fairly normal distribution
# Outcome - discrete integer (number of stops)
# Likely need Poisson regression
ggplot(data=busAmmenities)+
  geom_histogram(aes(x=overallScore))

bus_utm <- st_transform(busAmmenities, crs =32613)
bus_ppp <- as.ppp(bus_utm)

busPPPDists <- data.frame(type=marks(bus_ppp), nn=nndist(bus_ppp)) %>% 
  select(type.StopId, nn, type.overallScore, type.StopAbbr,type.OnStreet, type.AtStreet,
         type.Lon, type.Lat,type.GeoStatus, type.Bench, type.Shelter, type.Lighting,
         type.Garbage, type.Telephone, type.SignPost, type.Bicycle, type.Urban,
         type.NAMELSAD10, type.ACS12_ID, type.Pop2010, type.PovertyRat, type.MedianFami,
         type.Shape__Are, type.Shape__Len
         ) %>% 
  mutate(popDensity = type.Pop2010 / type.Shape__Are)
# marks(busPPPDists) <- nndist(bus_ppp)
ggplot(data=busPPPDists)+
  geom_histogram(aes(x=nn), binwidth = 100)

ggplot(data=busPPPDists %>% filter(nn<400))+
  geom_histogram(aes(x=nn))


# g_bus <- Gest(bus_ppp)
# plot(g_bus)
# 
# f_bus <- Fest(bus_ppp)
# plot(f_bus)
# distances <- distfun(bus_ppp)

# distances(bus_ppp[1])
busSubSet <- busPPPDists %>% 
  filter(nn<1000)

# spglmMod <- spmodel::spglm(type.overallScore~nn+type.PovertyRat+type.Urban+popDensity,
#                          family = poisson, 
#                          data = busSubSet, xcoord="type.Lon", ycoord="type.Lat")
# summary(spglmMod)

regMod <- glm(type.overallScore~nn+type.PovertyRat+type.Urban+popDensity, family = poisson(link="log"),
                         data = busPPPDists)
summary(regMod)

ggplot(data = busPPPDists, aes(x=nn, y=type.overallScore))+
  geom_point()




busPoints <- st_as_sf(busPPPDists, coords=c("type.Lon", "type.Lat"))

# SAR Model
sarMod <- spautor(type.overallScore~nn+type.PovertyRat+type.Urban+popDensity, family = poisson(link="log"),
                  data = busPoints, spcov_type = "sar", cutoff = 1000)
summary(sarMod)


AIC(spglmMod, regMod, sarMod)
