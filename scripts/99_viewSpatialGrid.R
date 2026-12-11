library(ggplot2)
library(tidyterra)
library(ggspatial)

# 1. Fill your skeleton raster with values so it can be visualised
values(target_raster) <- 1:ncell(target_raster)

# 2. Build the plot with the lowercase type and a fixed macro zoom level
ggplot() +
  # Use lowercase "osm" and force a low zoom level (e.g., 3 or 4) for this continent-scale area
  annotation_map_tile(type = "osm", zoom = 3, alpha = 0.7) +
  
  # Layer your target raster on top
  geom_spatraster(data = target_raster, alpha = 0.5) + 
  
  # Ensure ggplot2 knows the active coordinate system
  coord_sf(crs = 3338) + 
  
  scale_fill_viridis_c(na.value = "transparent", name = "Value") +
  theme_minimal() +
  labs(
    title = "Alaska Grid Layout with Basemap",
    subtitle = "Projection: EPSG:3338 (Alaska Albers)"
  )