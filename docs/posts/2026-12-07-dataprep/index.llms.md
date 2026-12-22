**Where this fits.** This first post builds the dataset used in the rest of the analysis. It explains how each variable in the final model was constructed, and which R packages and functions were used to extract it, so that the workflow can be reproduced. The output is a single table with one row per 100-ha hexagon and one column per covariate; the next post ([Finding the best predictors](../2026-12-07-regression1/)) narrows that table down to the strongest predictors.

The table below summarizes each variable: what it measures, its data source and year, and its role in the final model.

| Variable | What it measures | Source (year) | Role in the model |
|----|----|----|----|
| Deforested area | Forest area cleared by mining per hexagon (m²) | MAAP (2026) | Response |
| Elevation | Height above sea level (m) | SRTM DEM | In final model |
| Slope | Terrain steepness (°) | Derived from DEM | In final model |
| Aspect | Terrain orientation (°) | Derived from DEM | Screened out (collinear) |
| Roughness | Terrain ruggedness | Derived from DEM | Screened out (collinear) |
| Tree cover | Percent tree cover before disturbance (2010) | MODIS MOD44B | Candidate, not retained |
| Forest integrity (FLII) | How intact the forest was (2016) | FLII | In final model |
| Population density | People per 100 m × 100 m cell (2026) | Population raster | Candidate, not retained |
| Distance to urban areas | Proximity to mapped urban infrastructure | MapBiomas (2024) | Candidate, not retained |
| Distance to rivers | Proximity to watercourses (single and double lines) | IGM (2025) | Candidate, not retained |
| Distance to roads | Proximity to roads | OSM (2026) | Candidate, not retained |
| Distance to markets | Proximity to markets | OSM (2026) | In final model |
| Distance to fuel stations | Proximity to gas stations | OSM (2026) | Candidate, not retained |
| Public buildings | Number of public buildings inside the hexagon | OSM (2026) | In final model |

*“Screened out (collinear)” means the variable was dropped before modelling because it duplicated another variable; “candidate, not retained” means it was tested but not selected in the final model.*

## Load packages 📦

First we load some R packages

Code

``` downlit

library(grateful) # Facilitate Citation of R Packages
library(readxl) # Read Excel Files
library(readr) # Read CSV Files
library(sf) # Simple Features for R
library(leaflet) # maps in html
library(mapview) # Interactive Viewing of Spatial Data in R
library(DT) # datatable
library(kableExtra) # Construct Complex Table with 'kable' and Pipe Syntax
library(tidyverse) # Easily Install and Load the 'Tidyverse'
# library(glue) # Functions for string interpolation
library(terra) # Raster analisys
library(elevatr) # Elevation download and extraction
library(tmap) # Map visualization

# for mapview
# Replace CartoDB with open providers (e.g., Esri and OpenStreetMap)
mapviewOptions(
  basemaps = c("Esri.WorldGrayCanvas", "OpenStreetMap", "Esri.WorldImagery", "OpenTopoMap")
)
```

## Load spatial data 🛢️

Code

``` r
### y 
Deforest <- st_read("C:/github/WCS-Risk-Analysis-Regression/posts/2026-12-07-dataprep/data/2026_MAAP_Report_249_Amazon_Mining_Napo/PM001_SUPERFICIE_DEFORESTADA.shp") |> st_zm(drop = TRUE, what = "ZM") # deforestation by alluvial mining
#> Reading layer `PM001_SUPERFICIE_DEFORESTADA' from data source 
#>   `C:\github\WCS-Risk-Analysis-Regression\posts\2026-12-07-dataprep\data\2026_MAAP_Report_249_Amazon_Mining_Napo\PM001_SUPERFICIE_DEFORESTADA.shp' 
#>   using driver `ESRI Shapefile'
#> Simple feature collection with 1788 features and 13 fields
#> Geometry type: POLYGON
#> Dimension:     XYZ
#> Bounding box:  xmin: 173121.6 ymin: 9865997 xmax: 223162.8 ymax: 9892950
#> z_range:       zmin: 0 zmax: 0
#> Projected CRS: WGS 84 / UTM zone 18S

### AOI 
area <- st_read("C:/github/WCS-Risk-Analysis-Regression/posts/2026-12-07-dataprep/data/01_Study_Area/01_Study_Area_SNAPP_AGM.shp")
#> Reading layer `01_Study_Area_SNAPP_AGM' from data source 
#>   `C:\github\WCS-Risk-Analysis-Regression\posts\2026-12-07-dataprep\data\01_Study_Area\01_Study_Area_SNAPP_AGM.shp' 
#>   using driver `ESRI Shapefile'
#> Simple feature collection with 4 features and 12 fields
#> Geometry type: POLYGON
#> Dimension:     XY
#> Bounding box:  xmin: 169282.3 ymin: 9853604 xmax: 207428.1 ymax: 9891015
#> Projected CRS: WGS 84 / UTM zone 18S
hexagons <- st_read("C:/github/WCS-Risk-Analysis-Regression/posts/2026-12-07-dataprep/data/02_Analysis_Units/02_Analysis_Units_100_ha.shp")
#> Reading layer `02_Analysis_Units_100_ha' from data source 
#>   `C:\github\WCS-Risk-Analysis-Regression\posts\2026-12-07-dataprep\data\02_Analysis_Units\02_Analysis_Units_100_ha.shp' 
#>   using driver `ESRI Shapefile'
#> Simple feature collection with 745 features and 3 fields
#> Geometry type: POLYGON
#> Dimension:     XY
#> Bounding box:  xmin: 168642.3 ymin: 9853037 xmax: 208048.9 ymax: 9892041
#> Projected CRS: WGS 84 / UTM zone 18S

### Covs
urban_area <- st_read("C:/github/WCS-Risk-Analysis-Regression/posts/2026-12-07-dataprep/data/2024_MAPBIOMAS_Urban_Infrastructure/2024_MAPBIOMAS_Urban_Infrastructure.shp")
#> Reading layer `2024_MAPBIOMAS_Urban_Infrastructure' from data source 
#>   `C:\github\WCS-Risk-Analysis-Regression\posts\2026-12-07-dataprep\data\2024_MAPBIOMAS_Urban_Infrastructure\2024_MAPBIOMAS_Urban_Infrastructure.shp' 
#>   using driver `ESRI Shapefile'
#> Simple feature collection with 354 features and 5 fields
#> Geometry type: POLYGON
#> Dimension:     XY
#> Bounding box:  xmin: 167990.5 ymin: 9852042 xmax: 209353.3 ymax: 9892941
#> Projected CRS: WGS 84 / UTM zone 18S
river2 <- st_read("C:/github/WCS-Risk-Analysis-Regression/posts/2026-12-07-dataprep/data/2025_IGM_Rivers_Double/2025_IGM_Rivers_Double.shp")
#> Reading layer `2025_IGM_Rivers_Double' from data source 
#>   `C:\github\WCS-Risk-Analysis-Regression\posts\2026-12-07-dataprep\data\2025_IGM_Rivers_Double\2025_IGM_Rivers_Double.shp' 
#>   using driver `ESRI Shapefile'
#> Simple feature collection with 541 features and 14 fields
#> Geometry type: MULTIPOLYGON
#> Dimension:     XY
#> Bounding box:  xmin: 801495.4 ymin: 9810902 xmax: 1153298 ymax: 10048560
#> Projected CRS: WGS 84 / UTM zone 17S
river1 <- st_read("C:/github/WCS-Risk-Analysis-Regression/posts/2026-12-07-dataprep/data/2025_IGM_Rivers_Single/2025_IGM_Rivers_Single.shp")
#> Reading layer `2025_IGM_Rivers_Single' from data source 
#>   `C:\github\WCS-Risk-Analysis-Regression\posts\2026-12-07-dataprep\data\2025_IGM_Rivers_Single\2025_IGM_Rivers_Single.shp' 
#>   using driver `ESRI Shapefile'
#> Simple feature collection with 335602 features and 11 fields
#> Geometry type: MULTILINESTRING
#> Dimension:     XY
#> Bounding box:  xmin: 491519.9 ymin: 9444651 xmax: 1156545 ymax: 10165560
#> Projected CRS: WGS 84 / UTM zone 17S
populated <- st_read("C:/github/WCS-Risk-Analysis-Regression/posts/2026-12-07-dataprep/data/2025_INEC_GOOGLE_Locations_Point/2025_INEC_GOOGLE_Locations_Point.shp")
#> Reading layer `2025_INEC_GOOGLE_Locations_Point' from data source 
#>   `C:\github\WCS-Risk-Analysis-Regression\posts\2026-12-07-dataprep\data\2025_INEC_GOOGLE_Locations_Point\2025_INEC_GOOGLE_Locations_Point.shp' 
#>   using driver `ESRI Shapefile'
#> Simple feature collection with 11 features and 8 fields
#> Geometry type: POINT
#> Dimension:     XY
#> Bounding box:  xmin: 172484.7 ymin: 9868071 xmax: 208908.5 ymax: 9883963
#> Projected CRS: WGS 84 / UTM zone 18S
gas_market <- st_read("C:/github/WCS-Risk-Analysis-Regression/posts/2026-12-07-dataprep/data/2026_OSM_Gas_S_Markets_Points/2026_OSM_Gas_S_Markets_Points.shp") |> st_zm(drop = TRUE, what = "ZM")
#> Reading layer `2026_OSM_Gas_S_Markets_Points' from data source 
#>   `C:\github\WCS-Risk-Analysis-Regression\posts\2026-12-07-dataprep\data\2026_OSM_Gas_S_Markets_Points\2026_OSM_Gas_S_Markets_Points.shp' 
#>   using driver `ESRI Shapefile'
#> Simple feature collection with 44 features and 47 fields
#> Geometry type: POINT
#> Dimension:     XYZ
#> Bounding box:  xmin: 108876.9 ymin: 9809500 xmax: 242848.4 ymax: 9935762
#> z_range:       zmin: 0 zmax: 0
#> Projected CRS: WGS 84 / UTM zone 18S
road <- st_read("C:/github/WCS-Risk-Analysis-Regression/posts/2026-12-07-dataprep/data/2026_Roads_OSM_Ecuador/roads_lines_Napo.gpkg") |> st_transform(crs(Deforest))
#> Reading layer `roads_lines' from data source 
#>   `C:\github\WCS-Risk-Analysis-Regression\posts\2026-12-07-dataprep\data\2026_Roads_OSM_Ecuador\roads_lines_Napo.gpkg' 
#>   using driver `GPKG'
#> Simple feature collection with 3657 features and 25 fields
#> Geometry type: MULTILINESTRING
#> Dimension:     XY
#> Bounding box:  xmin: -78.1057 ymin: -1.469084 xmax: -77.3293 ymax: -0.8136345
#> Geodetic CRS:  WGS 84
buildings <- st_read("C:/github/WCS-Risk-Analysis-Regression/posts/2026-12-07-dataprep/data/2026_Buildings/Buildings_Napo.gpkg") |> st_transform(crs(Deforest))
#> Reading layer `buildings' from data source 
#>   `C:\github\WCS-Risk-Analysis-Regression\posts\2026-12-07-dataprep\data\2026_Buildings\Buildings_Napo.gpkg' 
#>   using driver `GPKG'
#> Simple feature collection with 13571 features and 25 fields
#> Geometry type: POLYGON
#> Dimension:     XY
#> Bounding box:  xmin: -78.05526 ymin: -1.384314 xmax: -77.34718 ymax: -0.8916452
#> Geodetic CRS:  WGS 84


PA <- st_read("C:/github/WCS-Risk-Analysis-Regression/posts/2026-12-07-dataprep/data/2026_Protected_Areas/WDPCA_v5_-1386159677785666403.gpkg") |> st_transform(crs(Deforest))
#> Reading layer `WDPCA_poly_Latest' from data source 
#>   `C:\github\WCS-Risk-Analysis-Regression\posts\2026-12-07-dataprep\data\2026_Protected_Areas\WDPCA_v5_-1386159677785666403.gpkg' 
#>   using driver `GPKG'
#> Simple feature collection with 109 features and 33 fields
#> Geometry type: MULTIPOLYGON
#> Dimension:     XY
#> Bounding box:  xmin: -93.00765 ymin: -4.841485 xmax: -75.18997 ymax: 3.395768
#> Geodetic CRS:  WGS 84

# this part is slow!
pop_den <- terra::rast("C:/github/WCS-Risk-Analysis-Regression/posts/2026-12-07-dataprep/data/2026_Pop_Density/ecu_pop_2026_CN_100m_R2025A_v1.tif") |> project(crs(Deforest))
#> 
|---------|---------|---------|---------|
=========================================
                                          


# We used the following layers:
# 
# - Deforestation by alluvial mining.
# - Area of interest: four Napo river basins plus sector C.
# - Hexagons of 100 hectares each (our unit of analysis).
# - Urban areas, mainly infrastructure mapped by MapBiomas.
# - Rivers: single-line and double-line layers.
# - Populated places from Google (of limited quality).
# - Fuel stations and markets from OpenStreetMap.
# - Roads from OpenStreetMap.
# - Buildings from OpenStreetMap.
# - Protected areas from WDPCA.
# - Population density, as the mean over 100 m × 100 m cells.
```

### Let’s make a simple and interactive map 🗺

Code

``` downlit

################# Mapview
# Combine several layers with different extents
m <- mapview(area, alpha=0.5, alpha.regions = 0.1, color = "salmon", col.regions="salmon") +
  mapview(road, color = "brown", alpha=0.25) + 
  #mapview(buildings, alpha=0.5, alpha.regions = 0.2, color = "gray", col.regions="gray") + 
  mapview(PA, alpha=0.5, alpha.regions = 0.2, color = "green", col.regions="green") + 
  mapview(hexagons, alpha=0.5, alpha.regions = 0.2, color = "purple", col.regions="purple") + 
  mapview(Deforest, alpha=0.5, color = "red", col.regions="red") 
  #mapview(urban_area, alpha=0.5, alpha.regions = 0.2, color = "gold", col.regions="gold")  
    

  

# Get the bounding box of the layer you want to zoom to (must be in WGS84 / EPSG:4326)
bbox <- st_bbox(st_transform(hexagons, 4326))

# Update the underlying leaflet map view
m@map <- m@map %>% 
  fitBounds(
    lng1 = as.numeric(bbox["xmin"]),
    lat1 = as.numeric(bbox["ymin"]),
    lng2 = as.numeric(bbox["xmax"]),
    lat2 = as.numeric(bbox["ymax"])
  )

m
```

> Red shows deforestation by alluvial mining.

## Get elevation and derived terrain 📡

Elevation came from a digital elevation model (DEM) downloaded with `get_elev_raster`; from it we derived slope, aspect, and roughness maps.

Code

``` downlit

# let make a 3K buffer around the hexagons
datos_sf_buff  <- st_buffer(hexagons, 3000)
# get elevation raster from AWS using the 3K buffer
elevation_detailed <- rast(get_elev_raster(datos_sf_buff, z = 9, clip="bbox", neg_to_na=TRUE))
# fix name
names(elevation_detailed) <- "elevation"

slope_map<-terrain(elevation_detailed, v="slope", unit='degrees', neighbors=8)
aspect_map<-terrain(elevation_detailed, v="aspect", unit='degrees', neighbors=8)
roughness_map <- terrain(elevation_detailed, v = c("roughness"))

# make a stack
terrain_covs <- c(elevation_detailed, slope_map, aspect_map, roughness_map)

# plot the map
tm_shape (terrain_covs) +
  tm_raster (palette = "-RdYlGn",
             style = "cont"
#             col.legend =tm_legend(
#                orientation = "landscape")
            ) + #

  tm_facets (ncol=4) + # ncol=2
  tm_layout (panel.labels = c("Elevation", 
                             "Slope",
                             "Aspect",
                             "Roughness"),
            scale = 0.7) +
tm_shape(hexagons) +
  tm_lines()
```

[![](index_files/figure-html/elev-1.png)](index_files/figure-html/elev-1.png)

Code

``` downlit
  

####################################3
#### Load forest map... it is huge!

# per_tree_cov <- rast("C:/CodigoR/WCS-CameraTrap/raster/latlon/Veg_Cont_Fields_Yearly_250m_v61/Perc_TreeCov/MOD44B_Perc_TreeCov_2010_065.tif") |> project(crs(Deforest), threads = 5,      # Or an integer like threads = 8
# filename = "C:/github/WCS-Risk-Analysis-Regression/posts/2026-12-07-dataprep/data/2010_per_tree_cov/2010_per_tree_cov.tif") 
# 
# # cut the huge tree cover map to 3K buffer
# per_tree_cov_cropped <- crop(per_tree_cov, elevation_detailed)
# 
# # save per_tree_cov_cropped SpatRaster to a GeoTIFF file
# writeRaster(per_tree_cov_cropped, filename = "C:/github/WCS-Risk-Analysis-Regression/posts/2026-12-07-dataprep/data/2010_per_tree_cov/per_tree_cov_cropped.tif", overwrite = TRUE)
# ####################################
# 


# load per_tree_cov_cropped
per_tree_cov_cropped <- rast("C:/github/WCS-Risk-Analysis-Regression/posts/2026-12-07-dataprep/data/2010_per_tree_cov/per_tree_cov_cropped.tif")

per_tree_cov_cropped[per_tree_cov_cropped >= 100] <- NA # Replace values >= 100 with NA

names(per_tree_cov_cropped) <- "tree_cov"

# lets remove the huge map from memory to save RAM
# rm(per_tree_cov)

# Forest Integrity Index
FLII2016 <- rast("C:/CodigoR/WCS_2024/FLI/raster/FLII_final/FLII_2016.tif") |> project(crs(Deforest), threads = 6)
# cut the huge FLII map to 3K buffer
FLII2016_cropped <- crop(FLII2016, elevation_detailed)
names(FLII2016_cropped) <- "flii_2016"
# lets remove the huge map from memory to save RAM
rm(FLII2016)

# plot the FLII  map
tm_shape (FLII2016_cropped) +
  tm_raster (palette = "-RdYlGn",
             style = "cont"
#             col.legend =tm_legend(
#                orientation = "landscape")
            ) + #
  # tm_facets (ncol=4) + # ncol=2
  tm_layout (panel.labels = c("Flii"),
            scale = 0.7) +
tm_shape(hexagons) +
  tm_lines()
```

[![](index_files/figure-html/elev-2.png)](index_files/figure-html/elev-2.png)

Code

``` downlit
  

# plot the Percent tree cover map
tm_shape (per_tree_cov_cropped) +
  tm_raster (palette = "-RdYlGn",
             style = "cont"
#             col.legend =tm_legend(
#                orientation = "landscape")
            ) + #
  # tm_facets (ncol=4) + # ncol=2
  tm_layout (panel.labels = c("% Tree Cover"),
            scale = 0.7) +
tm_shape(hexagons) +
  tm_lines()
```

[![](index_files/figure-html/elev-3.png)](index_files/figure-html/elev-3.png)

Code

``` downlit
  



################ extract
# extract covs using points (datos_sf) and add to sites
# covs <- cbind(sites, terra::extract(SiteCovsRast, sites))

elev <- terra::extract(elevation_detailed, hexagons, fun = mean, na.rm = TRUE)
# forest_typ <- terra::extract(forest_type_cropped, datos_sf)
tree_cov <- terra::extract(per_tree_cov_cropped, hexagons, fun = mean, na.rm = TRUE)
slope <- terra::extract(slope_map, hexagons, fun = mean, na.rm = TRUE)
aspect <- terra::extract(aspect_map, hexagons, fun = mean, na.rm = TRUE)
roughness <- terra::extract(roughness_map, hexagons, fun = mean, na.rm = TRUE)
flii <- terra::extract(FLII2016_cropped, hexagons, fun = mean, na.rm = TRUE)
population <- terra::extract(pop_den, hexagons, fun = mean, na.rm = TRUE)

########### join in a table
library(purrr)
df_list <- list(elev, tree_cov, slope, aspect, roughness, flii, population)

# Left join all dataframes by "id" (can swap with full_join, inner_join, etc.)
raster_df <- reduce(df_list, left_join, by = "ID")
```

> **IMPORTANT:**
>
> Using percent tree cover and the Forest Landscape Integrity Index (FLII) to predict mining risks circular reasoning: part of the “forest loss” is the outcome itself, so a strong tree-cover effect is partly the deforestation we are trying to explain. Unless we use pre-disturbance baselines (for example, 2010–2015), the model describes a correlation or a present-day snapshot, not a causal explanation — and this must be stated explicitly.

Here we use **FLII from 2016** and **percent tree cover from 2010** as covariates. Forest Landscape Integrity Index (FLII) was obtained from <https://www.forestlandscapeintegrity.com>. Percentage of tree cover was downloaded from [NASA-MODIS](https://modis.gsfc.nasa.gov/data/dataprod/mod44.php).

We also used elevation, slope, roughness, and aspect as covariates, and plotted the maps with `tmap`.

## Get some data from Open Street Map (OSM)

Here we download just public buildings.

Code

``` downlit
library(osmdata)
library(osmextract)
library(sf)

# 1. Define bounding box (e.g., for a city or custom sf bbox) CRS 4326 for OSM
bb_poly <- round(st_bbox(st_transform(area, 4326)), 6)  #datos_sf_buff) #getbb("Zipaquira, Colombia")


# 1. Create an sf polygon from your bounding box in CRS 4326 for OSM
# bb_poly <- st_as_sfc(st_bbox(c(xmin = -77.971356, ymin = -1.322813, 
#                                xmax = -77.628810, ymax = -0.984896), crs = 4326))

# 2. Download Ecuador's multipolygons layer filtered by your bbox
# 2. Define tag filters
bldg_tags <- paste0(
  "'public','civic','government','townhall','courthouse','school',",
  "'university','college','hospital','fire_station','police','library','museum'"
)
amen_tags <- paste0(
  "'townhall','courthouse','police','fire_station','post_office','library',",
  "'community_centre','social_facility','public_building','school',",
  "'university','college','hospital','clinic'"
)

# 3. Extract building footprints (MUST include 'geometry' in SELECT)
public_building_polygons <- oe_get(
  place = "Ecuador",
  layer = "multipolygons",
  boundary = bb_poly,
  boundary_type = "clipsrc",
  query = sprintf(
    "SELECT osm_id, name, building, amenity, geometry FROM multipolygons 
     WHERE building IN (%s) OR amenity IN (%s)",
    bldg_tags, amen_tags
  )
) |> mutate(geom_source = "polygon") |> 
     st_transform(crs(Deforest))
#> 0...10...20...30...40...50...60...70...80...90...100 - done.
#> Reading query `SELECT osm_id, name, building, amenity, geometry FROM multipolygons 
#>      WHERE building IN ('public','civic','government','townhall','courthouse','school','university','college','hospital','fire_station','police','library','museum') OR amenity IN ('townhall','courthouse','police','fire_station','post_office','library','community_centre','social_facility','public_building','school','university','college','hospital','clinic')'
#> from data source `C:\Users\usuario\AppData\Roaming\R\data\R\osmextract\geofabrik_ecuador-latest.gpkg' 
#>   using driver `GPKG'
#> Simple feature collection with 58 features and 4 fields
#> Geometry type: MULTIPOLYGON
#> Dimension:     XY
#> Bounding box:  xmin: -77.89156 ymin: -1.275398 xmax: -77.66662 ymax: -0.984896
#> Geodetic CRS:  WGS 84
```

## Organize the data 🗃️

Using [`terra::extract()`](https://rspatial.github.io/terra/reference/extract.html), we obtained each covariate value and added it to the table.

We overlay the 100-hectare hexagons (1 km²) on each covariate layer to get one value per hexagon: a mean distance, a presence/absence flag, or a count.

For gas stations, markets, urban areas, rivers, roads, and public buildings, we converted the layers to distances (in metres) and took the mean distance within each hexagon.

Code

``` downlit

# 1. Convert sf Points to terra SpatVector
market_pts_vect <- gas_market  |> filter(amenity=="marketplace") |> vect()
gas_pts_vect <- gas_market  |> filter(amenity=="fuel") |> vect()

# Line
road_pts_vect <- road |> vect()
river1_pts_vect <- river1 |> st_transform(crs(elevation_detailed)) |> vect()
river2_pts_vect <- river2 |> st_transform(crs(elevation_detailed)) |> vect()

# 2. Build a template raster matching your extent and resolution (e.g., 100 m)
r_template_maket <- rast(ext(elevation_detailed), resolution = 100, crs = crs(elevation_detailed))
r_template_gas <- rast(ext(gas_pts_vect), resolution = 100, crs = crs(elevation_detailed))
r_template_urban <- rast(ext(elevation_detailed), resolution = 100, crs = crs(elevation_detailed))
r_template_buildings <- rast(ext(elevation_detailed), resolution = 100, crs = crs(elevation_detailed))


# 2a Create a template raster with your desired resolution (in CRS linear units)
r_template_road <- rast(ext(road_pts_vect), resolution = 100, crs = crs(elevation_detailed))
r_template_river1 <- rast(ext(river1_pts_vect), resolution = 100, crs = crs(elevation_detailed))
r_template_river2 <- rast(ext(river2_pts_vect), resolution = 100, crs = crs(elevation_detailed))
r_template_public_b <- rast(ext(road_pts_vect), resolution = 100, crs = crs(elevation_detailed))



# 3. Compute distance to nearest point (in meters by default)
# Align extent, resolution, and origin
# Use method = "bilinear" for continuous data, or "near" for categorical data
market_dist_raster <- distance(r_template_maket, market_pts_vect) |> 
  resample(elevation_detailed, method = "bilinear") |> 
  crop(elevation_detailed)
gas_dist_raster <- distance(r_template_gas, gas_pts_vect) |> 
  resample(elevation_detailed, method = "bilinear") |> 
  crop(elevation_detailed)


# 3a Rasterize lines (non-NA on lines, NA elsewhere)
road_r_lines <- rasterize(road_pts_vect, r_template_road, field = 1)
river1_r_lines <- rasterize(river1_pts_vect, r_template_river1, field = 1)
river2_r_lines <- rasterize(river2_pts_vect, r_template_river2, field = 1)

# 3b Rasterize polygons (1 inside polygons, NA outside)
r_poly_raster_urban <- rasterize(vect(urban_area), r_template_urban, field = 1)
# r_poly_raster_building <- rasterize(vect(urban_area), r_template_urban, field = 1)
r_poly_raster_pub_building <- rasterize(vect(public_building_polygons), r_template_buildings, field = 1)




### LINE
# 4. Compute distance from every cell to the nearest line cell. Use for lines
road_dist_raster <- distance(road_r_lines) |> 
  resample(elevation_detailed, method = "bilinear") |> 
  crop(elevation_detailed)
river1_dist_raster <- distance(river1_r_lines) |> 
  resample(elevation_detailed, method = "bilinear") |> 
  crop(elevation_detailed)
river2_dist_raster <- distance(river2_r_lines) |> 
  resample(elevation_detailed, method = "bilinear") |> 
  crop(elevation_detailed)


### POLYGONS 
# 4a Compute distance (in map units, e.g., meters) to nearest polygon cell
urban_dist_raster <- distance(r_poly_raster_urban) |> 
  resample(elevation_detailed, method = "bilinear") |> 
  crop(elevation_detailed)

public_building_dist_raster <- distance(r_poly_raster_pub_building) |> 
  resample(elevation_detailed, method = "bilinear") |> 
  crop(elevation_detailed)

rast_distances <- c(urban_dist_raster,
                    public_building_dist_raster,
                    river2_dist_raster,
                    river1_dist_raster,
                    road_dist_raster,
                    gas_dist_raster,
                    market_dist_raster)

# add names                    
names(rast_distances) <- c("urban", "pub_building", "river2","river1","road","gas", "market")

# plot the raster distance maps
tm_shape (rast_distances) +
  tm_raster (palette = "-RdYlGn",
             style = "cont"
#             col.legend =tm_legend(
#                orientation = "landscape")
            ) + #

  tm_facets (ncol=3) + # ncol=2
  tm_layout (panel.labels = c("urban","pub_building", "river2","river1","road","gas", "market"),
            scale = 0.7) +
tm_shape(hexagons) +
  tm_lines()
```

[![](index_files/figure-html/organize-1.png)](index_files/figure-html/organize-1.png)

Code

``` downlit
  


################# Extract mean distance
rast_distances_extracted <- terra::extract(rast_distances, hexagons, fun = mean, na.rm = TRUE)

# extract raster and add to hexagons
```

### Overlap deforestation and hexagons get deforested area (m^2) per hexagon 🛠️

For each 100-ha hexagon we calculated the deforested percentage and the total deforested area in m².

Code

``` downlit

# Load your spatial data (shapefiles, geopackages, etc.)
grid_poly <- hexagons
target_poly <- Deforest

grid_poly <- hexagons %>%
  st_make_valid() %>%
  mutate(
    ID = row_number(),
    total_area = st_area(.)
  )

#############################
#### save hexagons
# st_write(grid_poly, "C:/github/WCS-Risk-Analysis-Regression/posts/2026-12-08-regression2/data/hexagons.gpkg")
########################
deforest_union <- Deforest %>%
  st_make_valid() %>%
  st_union()

summary_overlap <- st_intersection(grid_poly, deforest_union) %>%
  mutate(intersect_area = st_area(.)) %>%
  st_drop_geometry() %>%
  group_by(ID) %>%
  summarise(
    deforested_area = sum(intersect_area),
    percent_overlap = round(as.numeric((sum(intersect_area) / first(total_area)) * 100), 
                            digits = 1),
    .groups = "drop"
  )

zero_area <- 0 * grid_poly$total_area[1]

hexagons_final <- grid_poly %>%
  left_join(summary_overlap, by = "ID") %>%
  mutate(
    deforested_area = coalesce(deforested_area, zero_area),
    percent_overlap = replace_na(percent_overlap, 0),
    deforestation_present = as.integer(percent_overlap > 0)
  )



################
### Count the number of public buildings on each polygon
# Count how many smaller polygons intersect each larger polygon
hexagons_final$buildings <- lengths(st_intersects(hexagons, buildings))
###############

# hexagon_covs_full <- left_join( , by="ID")


# remove geometry and make data frame
deforestation_final <- hexagons_final |> 
                       st_drop_geometry() |> 
                       as.data.frame() |> 
                       dplyr::select("ID", "total_area", "deforested_area", 
                                     "percent_overlap", "deforestation_present", "buildings")

mapview(hexagons_final, zcol= "deforested_area", layer.name = "Deforested area by mining") + #, at = c(0, 1)) #burst = TRUE)
  mapview(Deforest, alpha=0.5, color = "red", col.regions="red", layer.name = "Deforestation by mining")
```

> The deforested area per hexagon is our response variable.

## Add all covariates to a single table 🔢

Code

``` downlit

regre_table1 <- left_join(deforestation_final, rast_distances_extracted, by="ID") 

regre_table <- left_join(regre_table1, raster_df) |> st_drop_geometry()
# hexagon_covs_full <- left_join(hexagons_final, raster_df, by="ID") 

datatable(regre_table)
```

Code

``` downlit
write_csv(regre_table, "C:/github/WCS-Risk-Analysis-Regression/posts/2026-12-07-regression1/data/regre_table.csv")
```

## Package Citation

Code

``` downlit
pkgs <- cite_packages(output = "paragraph", out.dir = ".") #knitr::kable(pkgs)
pkgs
```

We used R v. 4.6.1 ([R Core Team 2026](#ref-base)) and the following R packages: devtools v. 2.5.2 ([Wickham et al. 2026](#ref-devtools)), DT v. 0.34.0 ([Xie et al. 2025](#ref-DT)), elevatr v. 0.99.1 ([Hollister et al. 2025](#ref-elevatr)), kableExtra v. 1.4.1 ([Zhu 2026](#ref-kableExtra)), leaflet v. 2.2.3 ([Cheng et al. 2025](#ref-leaflet)), mapview v. 2.11.4 ([Appelhans et al. 2025](#ref-mapview)), osmdata v. 0.4.1 ([Mark Padgham et al. 2017](#ref-osmdata)), osmextract v. 0.6.0 ([Gilardi and Lovelace 2026](#ref-osmextract)), quarto v. 1.5.1 ([Allaire and Dervieux 2025](#ref-quarto)), rmarkdown v. 2.31 ([Xie et al. 2018](#ref-rmarkdown2018), [2020](#ref-rmarkdown2020); [Allaire et al. 2026](#ref-rmarkdown2026)), sf v. 1.1.1 ([Pebesma 2018](#ref-sf2018); [Pebesma and Bivand 2023](#ref-sf2023)), styler v. 1.11.0 ([Müller et al. 2025](#ref-styler)), terra v. 1.9.34 ([Hijmans et al. 2026](#ref-terra)), tidyverse v. 2.0.0 ([Wickham et al. 2019](#ref-tidyverse)), tmap v. 4.4.1 ([Tennekes 2018](#ref-tmap)).

## Session info

Session info

    #> ─ Session info ───────────────────────────────────────────────────────────────────────────────────────────────────────
    #>  setting  value
    #>  version  R version 4.6.1 (2026-06-24 ucrt)
    #>  os       Windows 10 x64 (build 19045)
    #>  system   x86_64, mingw32
    #>  ui       RTerm
    #>  language (EN)
    #>  collate  Spanish_Colombia.utf8
    #>  ctype    Spanish_Colombia.utf8
    #>  tz       America/Bogota
    #>  date     2026-12-20
    #>  pandoc   3.8.3 @ C:/Program Files/RStudio/resources/app/bin/quarto/bin/tools/ (via rmarkdown)
    #>  quarto   1.11.9 @ C:\\Users\\usuario\\AppData\\Local\\Programs\\Quarto\\bin\\quarto.exe
    #> 
    #> ─ Packages ───────────────────────────────────────────────────────────────────────────────────────────────────────────
    #>  package           * version   date (UTC) lib source
    #>  abind               1.4-8     2024-09-12 [1] CRAN (R 4.6.0)
    #>  base64enc           0.1-6     2026-02-02 [2] CRAN (R 4.6.0)
    #>  bit                 4.6.0     2025-03-06 [1] CRAN (R 4.6.1)
    #>  bit64               4.8.2     2026-05-19 [1] CRAN (R 4.6.1)
    #>  brew                1.0-10    2023-12-16 [1] CRAN (R 4.6.1)
    #>  bslib               0.11.0    2026-05-16 [2] CRAN (R 4.6.1)
    #>  cachem              1.1.0     2024-05-16 [2] CRAN (R 4.6.1)
    #>  cellranger          1.1.0     2016-07-27 [1] CRAN (R 4.6.1)
    #>  class               7.3-23    2025-01-01 [2] CRAN (R 4.6.1)
    #>  classInt            0.4-11    2025-01-08 [1] CRAN (R 4.6.1)
    #>  cli                 3.6.6     2026-04-09 [2] CRAN (R 4.6.0)
    #>  codetools           0.2-20    2024-03-31 [2] CRAN (R 4.6.1)
    #>  colorspace          2.1-2     2025-09-22 [1] CRAN (R 4.6.1)
    #>  cols4all            0.10      2025-10-27 [1] CRAN (R 4.6.1)
    #>  crayon              1.5.3     2024-06-20 [1] CRAN (R 4.6.1)
    #>  crosstalk           1.2.2     2025-08-26 [1] CRAN (R 4.6.1)
    #>  curl                7.1.0     2026-04-22 [1] CRAN (R 4.6.1)
    #>  data.table          1.18.4    2026-05-06 [1] CRAN (R 4.6.1)
    #>  DBI                 1.3.0     2026-02-25 [1] CRAN (R 4.6.1)
    #>  devtools            2.5.2     2026-04-30 [1] CRAN (R 4.6.2)
    #>  digest              0.6.39    2025-11-19 [2] CRAN (R 4.6.1)
    #>  dplyr             * 1.2.1     2026-04-03 [1] CRAN (R 4.6.1)
    #>  DT                * 0.34.0    2025-09-02 [1] CRAN (R 4.6.1)
    #>  e1071               1.7-17    2025-12-18 [1] CRAN (R 4.6.1)
    #>  elevatr           * 0.99.1    2025-09-10 [1] CRAN (R 4.6.1)
    #>  ellipsis            0.3.3     2026-04-04 [1] CRAN (R 4.6.2)
    #>  evaluate            1.0.5     2025-08-27 [2] CRAN (R 4.6.1)
    #>  farver              2.1.2     2024-05-13 [1] CRAN (R 4.6.1)
    #>  fastmap             1.2.0     2024-05-15 [2] CRAN (R 4.6.1)
    #>  forcats           * 1.0.1     2025-09-25 [1] CRAN (R 4.6.1)
    #>  fs                  2.1.0     2026-04-18 [2] CRAN (R 4.6.1)
    #>  generics            0.1.4     2025-05-09 [1] CRAN (R 4.6.1)
    #>  ggplot2           * 4.0.3     2026-04-22 [1] CRAN (R 4.6.1)
    #>  glue                1.8.1     2026-04-17 [1] CRAN (R 4.6.1)
    #>  grateful          * 0.3.0     2025-09-04 [1] CRAN (R 4.6.1)
    #>  gtable              0.3.6     2024-10-25 [1] CRAN (R 4.6.1)
    #>  hms                 1.1.4     2025-10-17 [1] CRAN (R 4.6.1)
    #>  htmltools           0.5.9     2025-12-04 [2] CRAN (R 4.6.1)
    #>  htmlwidgets         1.6.4     2023-12-06 [1] CRAN (R 4.6.1)
    #>  httr                1.4.8     2026-02-13 [1] CRAN (R 4.6.1)
    #>  jquerylib           0.1.4     2021-04-26 [2] CRAN (R 4.6.1)
    #>  jsonlite            2.0.0     2025-03-27 [2] CRAN (R 4.6.1)
    #>  kableExtra        * 1.4.1     2026-07-08 [1] CRAN (R 4.6.1)
    #>  KernSmooth          2.23-26   2025-01-01 [2] CRAN (R 4.6.1)
    #>  knitr               1.51      2025-12-20 [2] CRAN (R 4.6.1)
    #>  later               1.4.8     2026-03-05 [1] CRAN (R 4.6.1)
    #>  lattice             0.22-9    2026-02-09 [2] CRAN (R 4.6.1)
    #>  leafem              0.2.5     2025-08-28 [1] CRAN (R 4.6.1)
    #>  leaflegend          1.2.8     2026-05-16 [1] CRAN (R 4.6.1)
    #>  leaflet           * 2.2.3     2025-09-04 [1] CRAN (R 4.6.1)
    #>  leaflet.providers   3.0.0     2026-03-18 [1] CRAN (R 4.6.1)
    #>  leafpop             0.1.0     2021-05-22 [1] CRAN (R 4.6.1)
    #>  leafsync            0.1.0     2019-03-05 [1] CRAN (R 4.6.1)
    #>  lifecycle           1.0.5     2026-01-08 [2] CRAN (R 4.6.1)
    #>  logger              0.4.2     2026-05-10 [1] CRAN (R 4.6.1)
    #>  lubridate         * 1.9.5     2026-02-04 [1] CRAN (R 4.6.1)
    #>  lwgeom              0.2-16    2026-05-03 [1] CRAN (R 4.6.1)
    #>  magrittr            2.0.5     2026-04-04 [1] CRAN (R 4.6.1)
    #>  maptiles            0.11.0    2025-12-12 [1] CRAN (R 4.6.1)
    #>  mapview           * 2.11.4    2025-09-08 [1] CRAN (R 4.6.1)
    #>  memoise             2.0.1     2021-11-26 [2] CRAN (R 4.6.1)
    #>  osmdata           * 0.4.1     2026-09-01 [1] CRAN (R 4.6.2)
    #>  osmextract        * 0.6.0     2026-04-14 [1] CRAN (R 4.6.2)
    #>  otel                0.2.0     2025-08-29 [1] CRAN (R 4.6.1)
    #>  pillar              1.11.1    2025-09-17 [1] CRAN (R 4.6.1)
    #>  pkgbuild            1.4.8     2025-05-26 [1] CRAN (R 4.6.2)
    #>  pkgconfig           2.0.3     2019-09-22 [1] CRAN (R 4.6.1)
    #>  pkgload             1.5.3     2026-06-15 [1] CRAN (R 4.6.2)
    #>  png                 0.1-9     2026-03-15 [1] CRAN (R 4.6.0)
    #>  prettyunits         1.2.0     2023-09-24 [1] CRAN (R 4.6.1)
    #>  processx            3.9.0     2026-04-22 [1] CRAN (R 4.6.1)
    #>  progress            1.2.3     2023-12-06 [1] CRAN (R 4.6.1)
    #>  progressr           1.0.0     2026-07-04 [1] CRAN (R 4.6.1)
    #>  proxy               0.4-29    2025-12-29 [1] CRAN (R 4.6.1)
    #>  purrr             * 1.2.2     2026-04-10 [1] CRAN (R 4.6.1)
    #>  quarto            * 1.5.1     2025-09-04 [1] CRAN (R 4.6.2)
    #>  R.cache             0.17.0    2025-05-02 [1] CRAN (R 4.6.2)
    #>  R.methodsS3         1.8.2     2022-06-13 [1] CRAN (R 4.6.1)
    #>  R.oo                1.27.1    2025-05-02 [1] CRAN (R 4.6.1)
    #>  R.utils             2.13.0    2025-02-24 [1] CRAN (R 4.6.2)
    #>  R6                  2.6.1     2025-02-15 [2] CRAN (R 4.6.1)
    #>  raster              3.6-32    2025-03-28 [1] CRAN (R 4.6.1)
    #>  RColorBrewer        1.1-3     2022-04-03 [1] CRAN (R 4.6.0)
    #>  Rcpp                1.1.1-1.1 2026-04-24 [1] CRAN (R 4.6.1)
    #>  readr             * 2.2.0     2026-02-19 [1] CRAN (R 4.6.1)
    #>  readxl            * 1.5.0     2026-05-16 [1] CRAN (R 4.6.1)
    #>  renv                1.2.3     2026-05-16 [1] CRAN (R 4.6.1)
    #>  rlang               1.3.0     2026-07-05 [1] CRAN (R 4.6.2)
    #>  rmarkdown           2.31      2026-03-26 [2] CRAN (R 4.6.1)
    #>  rstudioapi          0.19.0    2026-06-11 [1] CRAN (R 4.6.1)
    #>  s2                  1.1.11    2026-06-01 [1] CRAN (R 4.6.1)
    #>  S7                  0.2.2     2026-04-22 [1] CRAN (R 4.6.1)
    #>  sass                0.4.10    2025-04-11 [2] CRAN (R 4.6.1)
    #>  satellite           1.0.6     2025-08-21 [1] CRAN (R 4.6.1)
    #>  scales              1.4.0     2025-04-24 [1] CRAN (R 4.6.1)
    #>  sessioninfo         1.2.4     2026-06-04 [1] CRAN (R 4.6.2)
    #>  sf                * 1.1-1     2026-05-06 [1] CRAN (R 4.6.1)
    #>  slippymath          0.3.1     2019-06-28 [1] CRAN (R 4.6.1)
    #>  sp                  2.2-1     2026-02-13 [1] CRAN (R 4.6.1)
    #>  spacesXYZ           1.6-0     2025-06-06 [1] CRAN (R 4.6.1)
    #>  stars               0.7-2     2026-04-03 [1] CRAN (R 4.6.1)
    #>  stringi             1.8.7     2025-03-27 [1] CRAN (R 4.6.0)
    #>  stringr           * 1.6.0     2025-11-04 [1] CRAN (R 4.6.1)
    #>  styler            * 1.11.0    2025-10-13 [1] CRAN (R 4.6.2)
    #>  svglite             2.2.2     2025-10-21 [1] CRAN (R 4.6.1)
    #>  systemfonts         1.3.2     2026-03-05 [1] CRAN (R 4.6.1)
    #>  terra             * 1.9-34    2026-06-19 [1] CRAN (R 4.6.1)
    #>  textshaping         1.0.5     2026-03-06 [1] CRAN (R 4.6.1)
    #>  tibble            * 3.3.1     2026-01-11 [1] CRAN (R 4.6.1)
    #>  tidyr             * 1.3.2     2025-12-19 [1] CRAN (R 4.6.1)
    #>  tidyselect          1.2.1     2024-03-11 [1] CRAN (R 4.6.1)
    #>  tidyverse         * 2.0.0     2023-02-22 [1] CRAN (R 4.6.1)
    #>  timechange          0.4.0     2026-01-29 [1] CRAN (R 4.6.1)
    #>  tmap              * 4.4-1     2026-06-26 [1] CRAN (R 4.6.1)
    #>  tmaptools           3.3       2025-07-24 [1] CRAN (R 4.6.1)
    #>  tzdb                0.5.0     2025-03-15 [1] CRAN (R 4.6.1)
    #>  units               1.0-1     2026-03-11 [1] CRAN (R 4.6.1)
    #>  usethis             3.2.2     2026-09-10 [1] CRAN (R 4.6.2)
    #>  uuid                1.2-2     2026-01-23 [1] CRAN (R 4.6.0)
    #>  vctrs               0.7.3     2026-04-11 [1] CRAN (R 4.6.1)
    #>  viridisLite         0.4.3     2026-02-04 [1] CRAN (R 4.6.1)
    #>  vroom               1.7.1     2026-03-31 [1] CRAN (R 4.6.1)
    #>  withr               3.0.3     2026-06-19 [1] CRAN (R 4.6.1)
    #>  wk                  0.9.5     2025-12-18 [1] CRAN (R 4.6.1)
    #>  xfun                0.60      2026-07-09 [1] CRAN (R 4.6.1)
    #>  XML                 3.99-0.23 2026-03-20 [1] CRAN (R 4.6.0)
    #>  xml2                1.6.0     2026-06-22 [1] CRAN (R 4.6.1)
    #>  yaml                2.3.12    2025-12-10 [2] CRAN (R 4.6.1)
    #> 
    #>  [1] C:/Users/usuario/AppData/Local/R/win-library/4.6
    #>  [2] C:/Program Files/R/R-4.6.1/library
    #>  * ── Packages attached to the search path.
    #> 
    #> ──────────────────────────────────────────────────────────────────────────────────────────────────────────────────────

Back to top

## References

Allaire, JJ, and Christophe Dervieux. 2025. *quarto: R Interface to “Quarto” Markdown Publishing System*. <https://doi.org/10.32614/CRAN.package.quarto>.

Allaire, JJ, Yihui Xie, Christophe Dervieux, et al. 2026. *rmarkdown: Dynamic Documents for r*. <https://github.com/rstudio/rmarkdown>.

Appelhans, Tim, Florian Detsch, Christoph Reudenbach, and Stefan Woellauer. 2025. *mapview: Interactive Viewing of Spatial Data in r*. <https://doi.org/10.32614/CRAN.package.mapview>.

Cheng, Joe, Barret Schloerke, Bhaskar Karambelkar, Yihui Xie, and Garrick Aden-Buie. 2025. *leaflet: Create Interactive Web Maps with the JavaScript “Leaflet” Library*. <https://doi.org/10.32614/CRAN.package.leaflet>.

Gilardi, Andrea, and Robin Lovelace. 2026. *osmextract: Download and Import Open Street Map Data Extracts*. <https://doi.org/10.32614/CRAN.package.osmextract>.

Hijmans, Robert J., Andrew Brown, and Márcia Barbosa. 2026. *terra: Spatial Data Analysis*. <https://doi.org/10.32614/CRAN.package.terra>.

Hollister, Jeffrey, Tarak Shah, Jakub Nowosad, Alec L. Robitaille, Marcus W. Beck, and Mike Johnson. 2025. *elevatr: Access Elevation Data from Various APIs*. <https://doi.org/10.5281/zenodo.8335450>.

Mark Padgham, Bob Rudis, Robin Lovelace, and Maëlle Salmon. 2017. “Osmdata.” *Journal of Open Source Software* 2 (14): 305. <https://doi.org/10.21105/joss.00305>.

Müller, Kirill, Lorenz Walthert, and Indrajeet Patil. 2025. *styler: Non-Invasive Pretty Printing of r Code*. <https://doi.org/10.32614/CRAN.package.styler>.

Pebesma, Edzer. 2018. “Simple Features for R: Standardized Support for Spatial Vector Data.” *The R Journal* 10 (1): 439–46. <https://doi.org/10.32614/RJ-2018-009>.

Pebesma, Edzer, and Roger Bivand. 2023. *Spatial Data Science: With applications in R*. Chapman and Hall/CRC. <https://doi.org/10.1201/9780429459016>.

R Core Team. 2026. *R: A Language and Environment for Statistical Computing*. R Foundation for Statistical Computing. <https://doi.org/10.32614/R.manuals>.

Tennekes, Martijn. 2018. “tmap: Thematic Maps in R.” *Journal of Statistical Software* 84 (6): 1–39. <https://doi.org/10.18637/jss.v084.i06>.

Wickham, Hadley, Mara Averick, Jennifer Bryan, et al. 2019. “Welcome to the tidyverse.” *Journal of Open Source Software* 4 (43): 1686. <https://doi.org/10.21105/joss.01686>.

Wickham, Hadley, Jim Hester, Winston Chang, and Jennifer Bryan. 2026. *devtools: Tools to Make Developing r Packages Easier*. <https://doi.org/10.32614/CRAN.package.devtools>.

Xie, Yihui, J. J. Allaire, and Garrett Grolemund. 2018. *R Markdown: The Definitive Guide*. Chapman; Hall/CRC. <https://yihui.org/rmarkdown/>.

Xie, Yihui, Joe Cheng, Xianying Tan, and Garrick Aden-Buie. 2025. *DT: A Wrapper of the JavaScript Library “DataTables”*. <https://doi.org/10.32614/CRAN.package.DT>.

Xie, Yihui, Christophe Dervieux, and Emily Riederer. 2020. *R Markdown Cookbook*. Chapman; Hall/CRC. <https://yihui.org/rmarkdown-cookbook>.

Zhu, Hao. 2026. *kableExtra: Construct Complex Table with “kable” and Pipe Syntax*. <https://doi.org/10.32614/CRAN.package.kableExtra>.

## Citation

BibTeX citation:

``` quarto-appendix-bibtex
@online{lizcano2026,
  author = {Lizcano, Diego},
  title = {Data Preparation: Extracting Covariates for the Regression
    Analysis},
  date = {2026-12-07},
  url = {https://dlizcano.github.io/WCS-Risk-Analysis-Regression/posts/2026-12-07-dataprep/},
  langid = {en}
}
```

For attribution, please cite this work as:

Lizcano, Diego. 2026. “Data Preparation: Extracting Covariates for the Regression Analysis.” December 7. <https://dlizcano.github.io/WCS-Risk-Analysis-Regression/posts/2026-12-07-dataprep/>.
