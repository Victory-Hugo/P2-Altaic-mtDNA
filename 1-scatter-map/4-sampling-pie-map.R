#! /usr/bin/env Rscript
# -*- coding: UTF-8 -*-

library(glue)
library(dplyr)
library(tidyr)
library(readr)
library(ggplot2)
library(scatterpie)
library(sf)
library(ggspatial)

#* —————— Read Main Data ——————
data <- read_csv(
  "/path/to/external/data/2-map-drawing/conf/pie-chart-data.csv",
  show_col_types = FALSE
)

#* Automatically detect all pie chart slice columns (excluding Size, Latitude, Longitude)
pie_cols <- setdiff(
  names(data),
  c("Size", "Latitude", "Longitude")
)

#* —————— Read Color Table and Generate Named Vector ——————
color_df <- read_csv(
  "/path/to/external/data/2-map-drawing/conf/color.csv",
  col_names = c("population", "color"),
  show_col_types = FALSE
)
colors <- setNames(color_df$color, color_df$population)

#* —————— Calculate Pie Chart Radius Mapping Parameters ——————
max_pie_size <- 5       # Maximum pie chart diameter
min_pie_size <- 0.5     # Minimum pie chart diameter

#* Apply log10(+1) transform to Size and linearly map to [min_pie_size, max_pie_size]
max_log_size <- max(log10(data$Size + 1))
min_log_size <- min(log10(data$Size + 1))
radius_scale <- (max_pie_size - min_pie_size) / (max_log_size - min_log_size)
radius_base  <- min_pie_size - min_log_size * radius_scale

#* —————— Read World Map Vector Data (shapefile) ——————
world_shp <- read_sf(
  "/path/to/maps/global-administrative-map-detailed/global-country-boundaries/world-map-countries.shp"
)

#* —————— Build Base Map p1 ——————
p1 <- ggplot() +
  geom_sf(
    data     = world_shp,
    fill     = "#abdfeb",
    color    = "white",
    linewidth = 0.1
  ) +
  coord_sf(
    xlim   = c(-180, 180),
    ylim   = c(-55, 83),
    expand = FALSE
  ) +
  theme(
    panel.background   = element_rect(fill = "#ffffff", colour = "white"),
    panel.grid         = element_blank(),
    axis.text          = element_blank(),
    axis.ticks         = element_blank(),
    axis.title         = element_blank()
  )

#* —————— 添加散点饼图 p2 ——————
p2 <- p1 +
  geom_scatterpie(
    data     = data,
    aes(
      x = Longitude,
      y = Latitude,
      r = log10(Size + 1) * radius_scale + radius_base
    ),
    cols      = pie_cols,
    color     = "#A0C7E3",
    linewidth = 0.3
  ) +
  scale_fill_manual(
    values = colors,
    breaks = sort(names(colors))  # Sort legend alphabetically
  ) +
  geom_scatterpie_legend(
    r        = c(
      log10(min(data$Size + 1)) * radius_scale + radius_base,
      log10(mean(data$Size + 1)) * radius_scale + radius_base,
      log10(max(data$Size + 1)) * radius_scale + radius_base
    ),
    x        = -150,
    y        = -30,
    labeller = function(x) round(10^((x - radius_base) / radius_scale)),
    size     = 3,
    n        = 3
  ) +
  theme(
    legend.text          = element_text(size = 6, colour = 'grey20'),
    legend.key.size      = unit(0.3, 'cm'),
    legend.key.spacing.y = unit(0, 'cm'),
    legend.title         = element_blank(),
    legend.position      = "bottom"
  )

#* —————— Display and Save ——————
print(p2)

ggsave(
  "/path/to/external/data/2-map-drawing/output/map.pdf",
  p2,
  height = 6,
  width  = 12,
  dpi    = 300
)

#* —————— Alternative style: use a topographic map as the basemap ——————
library(glue)
library(dplyr)
library(tidyr)
library(readr)
library(ggplot2)
library(scatterpie)
library(sf)
library(ggspatial)
library(terra)
library(ggnewscale)

#* —————— 4. Read World Administrative Boundary Vector Data ——————
world_shp <- read_sf(
  "/path/to/maps/global-administrative-map-detailed/global-country-boundaries/world-map-countries.shp"
)
#* —————— 5. Read and Process Global Natural Earth Raster Data ——————
world_raster <- terra::rast(
  "/path/to/maps/global-natural-earth-raster/HYP_HR_SR_W.tif"
) %>%
  aggregate(fact = 3)   #todo Downsampling factor can be adjusted as needed

#* —————— 6. Build and Layer All Map Elements ——————
p3 <- ggplot() +
    # Add raster layer using ggspatial's layer_spatial()
    layer_spatial(world_raster, alpha = 1) +
    scale_fill_identity() +
    # Create a new fill scale
    new_scale_fill() +
    # # Vector boundary (commented out)
    # geom_sf(
    #   data        = world_shp,
    #   inherit.aes = FALSE,
    #   fill        = "transparent",
    #   color       = "#3595C8",
    #   linewidth   = 0.00
    # ) +
    # Scatter pie charts
    geom_scatterpie(
      data     = data,
      aes(
        x = Longitude,
        y = Latitude,
        r = log10(Size + 1) * radius_scale + radius_base
         ),
      cols      = pie_cols,
      color     = "#A0C7E3",
      linewidth = 0.03
    ) +
    # Pie chart category colors
    scale_fill_manual(
      values = colors,
      breaks = sort(names(colors))  # Sort legend alphabetically
    ) +
    # Pie chart size legend
    geom_scatterpie_legend(
      r = c(
        log10(min(data$Size + 1)) * radius_scale + radius_base,
        log10(median(data$Size + 1)) * radius_scale + radius_base,
        log10(max(data$Size + 1)) * radius_scale + radius_base
      ),
      x        = -150,
      y        = -30,
      labeller = function(x) round(10^((x - radius_base) / radius_scale)),
      size     = 3,
      n        = 3
    ) 
#* —————— Display and Save New Map ——————
print(p3)
ggsave(p3, filename = "/path/to/external/data/2-map-drawing/output/map_with_raster.pdf",
       height = 6, width = 12, dpi = 400)

#* —————— p4: Show China Region Only, Excluding hspHAEAsiaN / hspHAEAsiaS ——————
exclude_cols <- c("hspHAEAsiaN", "hspHAEAsiaS")
pie_cols_china <- setdiff(pie_cols, exclude_cols)
colors_china   <- colors[!names(colors) %in% exclude_cols]

# layer_spatial forces coord_sf, which compresses longitude by cos(lat) and causes elliptical pie charts.
# Use annotation_raster instead (does not depend on coord_sf), combined with coord_fixed(ratio=1) to ensure circular pies.

# Crop raster to China extent (with a small margin to ensure edge pie charts have basemap background)
r_china <- terra::crop(world_raster, terra::ext(65, 145, 10, 62))

# 将 RGB 栅格转为 annotation_raster 所需的 color matrix
r_arr        <- as.array(r_china)          # [nrow, ncol, 3]，值域 0-255
r_rgb        <- rgb(r_arr[,,1], r_arr[,,2], r_arr[,,3], maxColorValue = 255)
dim(r_rgb)   <- dim(r_arr)[1:2]

china_xlim <- c(73, 136)
china_ylim <- c(18, 54)

# 只保留中国区域内的采样点
data_china_pts <- data %>%
  filter(Longitude >= china_xlim[1], Longitude <= china_xlim[2],
         Latitude  >= china_ylim[1], Latitude  <= china_ylim[2])

p4 <- ggplot() +
    annotation_raster(
      r_rgb,
      xmin = terra::xmin(r_china), xmax = terra::xmax(r_china),
      ymin = terra::ymin(r_china), ymax = terra::ymax(r_china),
      interpolate = TRUE
    ) +
    geom_scatterpie(
      data      = data_china_pts,
      aes(
        x = Longitude,
        y = Latitude,
        r = log10(Size + 1) * radius_scale + radius_base
      ),
      cols      = pie_cols_china,
      color     = "#A0C7E3",
      linewidth = 0.03
    ) +
    scale_fill_manual(
      values = colors_china,
      breaks = sort(names(colors_china))
    ) +
    geom_scatterpie_legend(
      r = c(
        log10(min(data_china_pts$Size + 1)) * radius_scale + radius_base,
        log10(median(data_china_pts$Size + 1)) * radius_scale + radius_base,
        log10(max(data_china_pts$Size + 1)) * radius_scale + radius_base
      ),
      x        = 76,
      y        = 20,
      labeller = function(x) round(10^((x - radius_base) / radius_scale)),
      size     = 3,
      n        = 3
    ) +
    # coord_fixed(ratio=1): 1 degree longitude = 1 degree latitude, keeping pie charts circular; clip="off" preserves edge pie charts
    coord_fixed(ratio = 1, xlim = china_xlim, ylim = china_ylim, clip = "off")

print(p4)
ggsave(p4, filename = "/path/to/external/data/2-map-drawing/output/map_china.pdf",
       height = 7, width = 10, dpi = 400)
