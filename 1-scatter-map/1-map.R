#! /usr/bin/env Rscript
# -*- coding: UTF-8 -*-

library(ggplot2)
library(dplyr)
library(readr)
library(terra)
library(sf)
library(scatterpie)
library(ggnewscale)

#* =====Argument Parsing=====
args <- commandArgs(trailingOnly = TRUE)
# args order: map data, color scheme, DEM, downsampling factor,
#             province polygon shp, dash-line shp, pie min radius, pie max radius,
#             display longitude west boundary, east boundary, latitude south boundary, north boundary, output PDF
input_map    <- args[1]   #* Province-level wide-format pie chart data
input_color  <- args[2]   #* Subsistence mode color scheme TSV
tif_path     <- args[3]   #* Global elevation DEM (single-band INT16)
agg_fact     <- as.integer(args[4])   #* Downsampling factor
shp_province <- args[5]   #* China province polygon shp (official 2026 map review)
shp_dashline <- args[6]   #* Ten-dash line shp
pie_min      <- as.numeric(args[7])   #* Pie chart minimum radius (degrees)
pie_max      <- as.numeric(args[8])   #* Pie chart maximum radius (degrees)
china_xmin   <- as.numeric(args[9])   #* Display longitude west boundary (from Config)
china_xmax   <- as.numeric(args[10])  #* Display longitude east boundary (from Config)
china_ymin   <- as.numeric(args[11])  #* Display latitude south boundary (from Config)
china_ymax   <- as.numeric(args[12])  #* Display latitude north boundary (from Config)
output_pdf   <- args[13]  #* Output PDF path

#* =====Read Color Scheme=====

dat_color <- read_tsv(
  input_color,
  col_names      = c("Subsistence_Mode", "color"), #* Subsistence mode, color
  show_col_types = FALSE
)
color_vec <- setNames(dat_color$color, dat_color$Subsistence_Mode) #* Named color vector

#* =====Read China Administrative Boundary Shp and Convert to Plain Coordinate Data Frame=====
# Note: geom_sf() is not used because geom_sf forces coord_sf,
# which compresses longitude and causes pie charts to appear as ellipses.
# Instead, st_coordinates() extracts coordinates for geom_polygon/geom_path rendering,
# compatible with coord_fixed(ratio=1) to ensure pie charts remain circular.

# Read province polygons and reproject to WGS84 (EPSG:4326)
shp_prov_raw <- st_read(shp_province, quiet = TRUE) |>
  st_transform(crs = 4326)  #* Ensure WGS84 geographic coordinates

# Extract province polygon coordinates (MULTIPOLYGON: X, Y, L1, L2, L3)
prov_coords <- as.data.frame(st_coordinates(shp_prov_raw))
prov_coords$poly_group <- interaction(prov_coords$L3, prov_coords$L2, prov_coords$L1) #* Unique polygon identifier

# Read dash line and reproject to WGS84
shp_dash_raw <- st_read(shp_dashline, quiet = TRUE) |>
  st_transform(crs = 4326)

# Extract dash line coordinates (compatible with both MULTILINESTRING / LINESTRING geometry types)
dash_coords <- as.data.frame(st_coordinates(shp_dash_raw))
if ("L2" %in% names(dash_coords)) {
  dash_coords$line_group <- interaction(dash_coords$L2, dash_coords$L1) #* Unique line segment identifier
} else {
  dash_coords$line_group <- factor(dash_coords$L1)
}

rm(shp_prov_raw, shp_dash_raw)
gc()

#* =====Read Map Data=====

dat_map <- read_tsv(input_map, show_col_types = FALSE)

# Determine pie chart slice columns (excluding Province, Latitude, Longitude, Size)
pie_cols <- setdiff(names(dat_map), c("Province", "Latitude", "Longitude", "Size"))
pie_cols <- intersect(pie_cols, names(color_vec))  #* Keep only columns with a defined color
pie_cols <- pie_cols[colSums(dat_map[pie_cols]) > 0]  #* Keep only columns with data

message("Pie chart category columns: ", paste(pie_cols, collapse = ", "))
message("Number of provinces (pie charts): ", nrow(dat_map))

#* =====Build Custom Basemap "Style 2 - Deep Blue Ocean" Color Function=====
# Color stops and positions are derived from CIMMultipartColorRamp in conf/0-LYH-Favorites.stylx
# Cumulative weights determine each stop's position in [0,1]

seg_weights <- c(0.1276, 0.1527, 0.1146, 0.1206, 0.1347,
                 0.0974, 0.0788, 0.0763, 0.0436, 0.0311, 0.0226)

# 12 color stops (from deep blue at low elevation to grey-green at high elevation)
stop_colors <- c(
  hsv(200.74/360, 0.551,  0.5765),          # Deep blue ocean (lowest point)
  rgb(113, 159, 176, maxColorValue = 255),   # Light blue coastal
  hsv(186.82/360, 0.2136, 0.8078),          # Light cyan-green
  rgb(210, 229, 228, maxColorValue = 255),   # Very light blue (near sea level)
  rgb(249, 245, 236, maxColorValue = 255),   # Off-white (sea level / lowlands)
  rgb(249, 245, 236, maxColorValue = 255),   # Off-white (plains)
  hsv(40.5/360,  0.1732, 0.9059),           # Sandy yellow lowlands
  rgb(226, 207, 175, maxColorValue = 255),   # Light sand
  rgb(219, 197, 152, maxColorValue = 255),   # Sandy brown
  rgb(200, 169, 118, maxColorValue = 255),   # Dark brown hills
  rgb(170, 164, 140, maxColorValue = 255),   # Grey-brown plateau
  hsv(105/360,   0.087,  0.5412)            # Grey-green mountaintops (highest point)
)

make_dem_color <- colorRampPalette(stop_colors, interpolate = "linear")

# Piecewise linear normalization: ensures sea level (0 m) is fixed at color ramp position sea_level_pos,
# so all negative elevations (ocean) remain stably in the blue range, preventing ocean from appearing yellow
# due to variation in the global minimum.
sea_level_pos <- 0.38  #* Sea level position in the color ramp (0.38 corresponds to the light blue zone, ensuring ocean is blue)

dem_to_rgb_matrix <- function(dem_matrix) {
  vals    <- as.vector(dem_matrix)
  has_neg <- any(vals < 0, na.rm = TRUE)
  has_pos <- any(vals > 0, na.rm = TRUE)

  if (has_neg && has_pos) {
    # Piecewise mapping: negative elevation -> [0, sea_level_pos], positive elevation -> [sea_level_pos, 1]
    v_min_ocean <- min(vals[vals < 0 & !is.na(vals)])
    v_max_land  <- max(vals[vals > 0 & !is.na(vals)])
    v_norm <- ifelse(
      is.na(vals), 0,
      ifelse(
        vals < 0,
        (vals - v_min_ocean) / (-v_min_ocean) * sea_level_pos, #* Ocean range
        sea_level_pos + (vals / v_max_land) * (1 - sea_level_pos) #* Land range
      )
    )
  } else {
    # No negative or no positive values: fall back to simple linear mapping
    v_min  <- min(vals, na.rm = TRUE)
    v_max  <- max(vals, na.rm = TRUE)
    v_norm <- ifelse(is.na(vals), 0, (vals - v_min) / max(v_max - v_min, 1))
  }

  v_norm <- pmax(0, pmin(1, v_norm))

  n_colors  <- 1000L
  color_lut <- make_dem_color(n_colors)
  idx       <- pmax(1L, pmin(n_colors, as.integer(v_norm * (n_colors - 1L)) + 1L))
  color_mat <- matrix(color_lut[idx], nrow = nrow(dem_matrix), ncol = ncol(dem_matrix))
  color_mat
}

#* =====Load DEM: Crop to China Region, Then Downsample, Then Reproject to EPSG:4326=====
# Operation order: crop (reduce data volume) -> aggregate (downsample) -> project (ensure coordinate consistency)
# Avoid projecting the global DEM directly to prevent memory overflow.

message("Loading DEM and cropping to China region...")
# DEM crop extent has an 8-degree margin beyond the display range to ensure edge pie charts have basemap background
dem_margin <- 8
china_ext <- terra::ext(
  china_xmin - dem_margin, china_xmax + dem_margin,
  china_ymin - dem_margin, china_ymax + dem_margin
)

r_full <- terra::rast(tif_path)
r_crop <- terra::crop(r_full, china_ext)   #* Load only the local subset
rm(r_full)
gc()

message(paste0("Downsampling factor = ", agg_fact, "..."))
r_agg <- terra::aggregate(r_crop, fact = agg_fact, fun = "mean")
rm(r_crop)
gc()

# Reproject to WGS84 (EPSG:4326) to match shp coordinate system
message("Reprojecting to EPSG:4326...")
r_china <- terra::project(r_agg, "EPSG:4326", method = "bilinear")
rm(r_agg)
gc()

message("Converting DEM to color matrix...")
elev_mat  <- as.matrix(r_china, wide = TRUE)
color_mat <- dem_to_rgb_matrix(elev_mat)

ext_china <- terra::ext(r_china)
rm(r_china, elev_mat)
gc()

#* =====Pie Chart Radius Parameters (pie_min / pie_max from Config)=====

log_sizes    <- log10(dat_map$Size + 1)
max_log_size <- max(log_sizes)
min_log_size <- min(log_sizes)
r_scale      <- (pie_max - pie_min) / max(max_log_size - min_log_size, 1e-9) #* Prevent division by zero
r_base       <- pie_min - min_log_size * r_scale

dat_map$radius <- log10(dat_map$Size + 1) * r_scale + r_base #* Pie chart radius per province

#* =====Longitude Compression Transform (Eliminate Horizontal Stretching)=====
# Root cause: coord_fixed(ratio=1) treats 1 degree longitude as equal to 1 degree latitude,
# but at 36 degrees N, 1 degree longitude is only cos(36 degrees) ~= 0.809 latitude units in actual distance,
# causing the map to stretch horizontally by ~1.24x.
# Solution: apply a compression transform to all longitude coordinates: x_s = (x-105)*cos(36)+105,
# so that 1 x-unit ~= 1 y-unit in the compressed coordinate system (both ~= 1 degree latitude in actual distance),
# ensuring the map is not stretched under coord_fixed(ratio=1) and pie charts remain circular.

lat_center <- 36.0                           # Central latitude of China (approximately 36 degrees N)
lon_center <- 105.0                          # Longitude compression reference point (central China)
lon_scale  <- cos(lat_center * pi / 180)     # ~= 0.809, longitude compression factor

compress_lon <- function(lon) (lon - lon_center) * lon_scale + lon_center  #* Longitude compression function

# Apply compression to all longitude data
prov_coords$X_s     <- compress_lon(prov_coords$X)      #* Province boundary polygon compressed longitude
dash_coords$X_s     <- compress_lon(dash_coords$X)      #* Dash line compressed longitude
dat_map$Lon_s       <- compress_lon(dat_map$Longitude)  #* Pie chart center compressed longitude

# Compute compressed coordinates for DEM raster and display extent
xmin_s     <- compress_lon(terra::xmin(ext_china))  #* Raster left boundary (compressed)
xmax_s     <- compress_lon(terra::xmax(ext_china))  #* Raster right boundary (compressed)
china_xlim_s <- compress_lon(c(china_xmin, china_xmax))  #* Display longitude range (compressed, from Config)

#* =====Plot China Map=====

china_ylim <- c(china_ymin, china_ymax)  #* From Config

dat_china <- dat_map |>
  filter(
    Longitude >= china_xmin, Longitude <= china_xmax,  #* Filter using original longitude (from Config)
    Latitude  >= china_ymin, Latitude  <= china_ymax
  )

colors_map <- color_vec[names(color_vec) %in% pie_cols] #* Keep only subsistence mode colors that actually appear

p <- ggplot() +
  # Basemap: DEM color matrix (compressed longitude coordinates; annotation_raster does not depend on coord_sf)
  annotation_raster(
    color_mat,
    xmin        = xmin_s,                  #* Raster left boundary (compressed longitude)
    xmax        = xmax_s,                  #* Raster right boundary (compressed longitude)
    ymin        = terra::ymin(ext_china),  #* Raster bottom boundary (latitude unchanged)
    ymax        = terra::ymax(ext_china),  #* Raster top boundary (latitude unchanged)
    interpolate = TRUE
  ) +
  # China province administrative boundary polygons (light blue, 50% transparency)
  geom_polygon(
    data    = prov_coords,
    aes(x = X_s, y = Y, group = poly_group), #* Use compressed longitude X_s
    fill      = "#AED6F1",
    color     = "#5DADE2",
    linewidth = 0.15,
    alpha     = 0.5
  ) +
  # Ten-dash line (South China Sea sovereignty line)
  geom_path(
    data    = dash_coords,
    aes(x = X_s, y = Y, group = line_group), #* Use compressed longitude X_s
    color     = "#2E86C1",
    linewidth = 0.5,
    alpha     = 0.8
  ) +
  # Pie charts (province-level subsistence mode distribution)
  geom_scatterpie(
    data      = dat_china,
    aes(
      x = Lon_s,    #* x-axis: compressed longitude (provincial capital)
      y = Latitude, #* y-axis: latitude (provincial capital, unchanged)
      r = radius    #* Pie chart radius: log-mapped sample size (circular in compressed coordinate system)
    ),
    cols      = pie_cols,  #* Data columns for each pie slice
    color     = "white",   #* Pie chart border color
    linewidth = 0.3        #* Border thickness
  ) +
  scale_fill_manual(
    values = colors_map,        #* Subsistence mode colors
    breaks = names(colors_map), #* Legend order
    name   = "Subsistence Mode"
  ) +
  # Pie chart size legend
  geom_scatterpie_legend(
    r = c(
      log10(min(dat_china$Size) + 1) * r_scale + r_base,    #* Minimum sample size radius
      log10(median(dat_china$Size) + 1) * r_scale + r_base, #* Median sample size radius
      log10(max(dat_china$Size) + 1) * r_scale + r_base     #* Maximum sample size radius
    ),
    x        = compress_lon(76),  #* Legend x position (compressed coordinates, corresponding to ~76 degrees E)
    y        = 21,                #* Legend y position (southern end)
    labeller = function(x) round(10^((x - r_base) / r_scale)), #* Back-calculate actual sample size
    size     = 3,
    n        = 3
  ) +
  # coord_fixed(ratio=1) ensures pie charts are circular in compressed coordinate system; clip="off" preserves edge pie charts
  coord_fixed(
    ratio = 1,
    xlim  = china_xlim_s,  #* Use compressed longitude range so the map is no longer horizontally stretched
    ylim  = china_ylim,
    clip  = "off"
  ) +
  labs(
    title    = "Altaic-speaking population mtDNA haplogroup subsistence mode distribution (province level)",
    subtitle = "Basemap: Custom Style 2 (Deep Blue Ocean) | Pie radius proportional to log10(n+1)"
  ) +
  theme_void(base_size = 10) +
  theme(
    plot.title    = element_text(size = 11, face = "bold", hjust = 0.5),
    plot.subtitle = element_text(size = 8,  hjust = 0.5, color = "grey40"),
    legend.position  = "right",
    legend.key.size  = unit(0.4, "cm"),
    legend.text      = element_text(size = 8),
    plot.margin      = margin(5, 10, 5, 5)
  )

#* =====Output PDF=====

ggsave(
  output_pdf,
  p,
  width  = 20,  #* Width 20 cm
  height = 14,  #* Height 14 cm
  units  = "cm",
  dpi    = 300
)

message("Map PDF saved: ", output_pdf)
