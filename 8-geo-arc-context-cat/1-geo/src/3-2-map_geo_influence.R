#! /usr/bin/env Rscript
# -*- coding: UTF-8 -*-

library(ggplot2)
library(dplyr)
library(readr)
library(terra)
library(sf)
library(scatterpie)
library(ggnewscale)

#* =====Argument parsing=====
args <- commandArgs(trailingOnly = TRUE)
# Argument order: map data, colors, DEM, aggregation factor,
#           province polygon shapefile, ten-dash-line shapefile, minimum pie radius, maximum pie radius,
#           display western longitude boundary, display eastern longitude boundary, display southern latitude boundary, display northern latitude boundary, output PDF
input_map    <- args[1]   #* Province-level wide-format pie-chart data
input_color  <- args[2]   #* geographic categorycolor TSV
tif_path     <- args[3]   #* Global elevation DEM (single-band INT16)
agg_fact     <- as.integer(args[4])   #* Aggregation factor
shp_province <- args[5]   #* China province polygon shapefile
shp_dashline <- args[6]   #* ten-dash-line shapefile
pie_min      <- as.numeric(args[7])   #* minimum pie-chart radius (degrees)
pie_max      <- as.numeric(args[8])   #* maximum pie-chart radius (degrees)
china_xmin   <- as.numeric(args[9])   #* display western longitude boundary
china_xmax   <- as.numeric(args[10])  #* display eastern longitude boundary
china_ymin   <- as.numeric(args[11])  #* display southern latitude boundary
china_ymax   <- as.numeric(args[12])  #* display northern latitude boundary
output_pdf   <- args[13]  #* Output PDF path

#* =====Read colors=====

# Read color table
dat_color <- read_tsv(
  input_color,
  show_col_types = FALSE
)
color_vec <- setNames(dat_color$color, dat_color$geo_category) #* named color vector

#* =====Read China administrative shapefiles and convert them to regular coordinate data frames=====
# Note: avoid geom_sf() because coord_sf compresses longitude and makes pie charts elliptical.
# Use st_coordinates() instead; it is compatible with coord_fixed(ratio=1).

# Read province polygons and transform to WGS84 (EPSG:4326).
shp_prov_raw <- st_read(shp_province, quiet = TRUE) |>
  st_transform(crs = 4326)  #* Ensure WGS84 geographic coordinates.

# Extract province polygon coordinates (MULTIPOLYGON).
prov_coords <- as.data.frame(st_coordinates(shp_prov_raw))
prov_coords$poly_group <- interaction(prov_coords$L3, prov_coords$L2, prov_coords$L1) #* unique polygon identifier

# Read ten-dash line.
shp_dash_raw <- st_read(shp_dashline, quiet = TRUE) |>
  st_transform(crs = 4326)

# Extract ten-dash-line coordinates, compatible with MULTILINESTRING / LINESTRING.
dash_coords <- as.data.frame(st_coordinates(shp_dash_raw))
if ("L2" %in% names(dash_coords)) {
  dash_coords$line_group <- interaction(dash_coords$L2, dash_coords$L1) #* unique line identifier
} else {
  dash_coords$line_group <- factor(dash_coords$L1)
}

rm(shp_prov_raw, shp_dash_raw)
gc()

#* =====Read map data=====

dat_map <- read_tsv(input_map, show_col_types = FALSE)

# Determine pie-slice columns, excluding Province, Latitude, Longitude, and Size.
pie_cols <- setdiff(names(dat_map), c("Province", "Latitude", "Longitude", "Size"))
pie_cols <- intersect(pie_cols, names(color_vec))  #* Keep only columns with configured colors.
pie_cols <- pie_cols[colSums(dat_map[pie_cols]) > 0]  #* Keep only columns with data.

message("Pie-chart category columns: ", paste(pie_cols, collapse = ", "))
message("Number of provinces (pie charts): ", nrow(dat_map))

#* =====Build DEM color mapping with a muted deep-blue ocean palette=====
# Color breakpoints come from the CIMMultipartColorRamp in a generic style file.
seg_weights <- c(0.1276, 0.1527, 0.1146, 0.1206, 0.1347,
                 0.0974, 0.0788, 0.0763, 0.0436, 0.0311, 0.0226)

# Twelve color breakpoints from deep-blue ocean to gray-green high mountains.
stop_colors <- c(
  hsv(200.74/360, 0.551,  0.5765),          # deep-blue ocean (lowest point)
  rgb(113, 159, 176, maxColorValue = 255),   # light-blue coast
  hsv(186.82/360, 0.2136, 0.8078),          # light cyan-green
  rgb(210, 229, 228, maxColorValue = 255),   # very light blue
  rgb(249, 245, 236, maxColorValue = 255),   # off-white (sea level)
  rgb(249, 245, 236, maxColorValue = 255),   # off-white (plains)
  hsv(40.5/360,  0.1732, 0.9059),           # sandy-yellow lowlands
  rgb(226, 207, 175, maxColorValue = 255),   # light sand
  rgb(219, 197, 152, maxColorValue = 255),   # sandy brown
  rgb(200, 169, 118, maxColorValue = 255),   # dark-brown hills
  rgb(170, 164, 140, maxColorValue = 255),   # gray-brown plateau
  hsv(105/360,   0.087,  0.5412)            # gray-green mountaintop (highest point)
)

make_dem_color <- colorRampPalette(stop_colors, interpolate = "linear")

# Piecewise linear normalization: fix sea level (0 m) at sea_level_pos so oceans stay blue.
sea_level_pos <- 0.38  #* Fixed sea-level position in the color ramp to keep oceans from appearing yellow.

dem_to_rgb_matrix <- function(dem_matrix) {
  vals    <- as.vector(dem_matrix)
  has_neg <- any(vals < 0, na.rm = TRUE)
  has_pos <- any(vals > 0, na.rm = TRUE)

  if (has_neg && has_pos) {
    v_min_ocean <- min(vals[vals < 0 & !is.na(vals)])
    v_max_land  <- max(vals[vals > 0 & !is.na(vals)])
    v_norm <- ifelse(
      is.na(vals), 0,
      ifelse(
        vals < 0,
        (vals - v_min_ocean) / (-v_min_ocean) * sea_level_pos,          #* ocean interval mapping
        sea_level_pos + (vals / v_max_land) * (1 - sea_level_pos)       #* land interval mapping
      )
    )
  } else {
    v_min  <- min(vals, na.rm = TRUE)
    v_max  <- max(vals, na.rm = TRUE)
    v_norm <- ifelse(is.na(vals), 0, (vals - v_min) / max(v_max - v_min, 1))
  }

  v_norm <- pmax(0, pmin(1, v_norm))

  n_colors  <- 1000L
  color_lut <- make_dem_color(n_colors)
  idx       <- pmax(1L, pmin(n_colors, as.integer(v_norm * (n_colors - 1L)) + 1L))
  matrix(color_lut[idx], nrow = nrow(dem_matrix), ncol = ncol(dem_matrix))
}

#* =====Load DEM: crop to the China region, aggregate, and project to EPSG:4326=====

message("Loading DEM and cropping to the China region...")
dem_margin <- 8  #* Expand the display bounds by 8 degrees so edge pies retain background coverage.
china_ext  <- terra::ext(
  china_xmin - dem_margin, china_xmax + dem_margin,
  china_ymin - dem_margin, china_ymax + dem_margin
)

r_full <- terra::rast(tif_path)
r_crop <- terra::crop(r_full, china_ext)   #* Load only China-region data.
rm(r_full)
gc()

message(paste0("Aggregation factor = ", agg_fact, "…"))
r_agg <- terra::aggregate(r_crop, fact = agg_fact, fun = "mean")
rm(r_crop)
gc()

message("Reprojecting to EPSG:4326...")
r_china <- terra::project(r_agg, "EPSG:4326", method = "bilinear")
rm(r_agg)
gc()

message("Converting DEM to a color matrix...")
elev_mat  <- as.matrix(r_china, wide = TRUE)
color_mat <- dem_to_rgb_matrix(elev_mat)

ext_china <- terra::ext(r_china)
rm(r_china, elev_mat)
gc()

#* =====Pie radius: logarithmic mapping of sample size=====

log_sizes    <- log10(dat_map$Size + 1)
max_log_size <- max(log_sizes)
min_log_size <- min(log_sizes)
r_scale      <- (pie_max - pie_min) / max(max_log_size - min_log_size, 1e-9) #* Avoid division by zero.
r_base       <- pie_min - min_log_size * r_scale

dat_map$radius <- log10(dat_map$Size + 1) * r_scale + r_base #* Pie radius for each province.

#* =====Longitude compression transform to remove horizontal stretching and keep pies circular under coord_fixed=====
# Reason: coord_fixed(ratio=1) treats 1 degree longitude as equal to 1 degree latitude, but at mid-latitudes in China
# 1 degree longitude is about cos(36 degrees)=0.809 latitude-degree distances, causing horizontal map stretching.
# Applying x_s = (x - 105) * cos(36 degrees) + 105 to all longitudes makes the coordinate system isotropic.

lat_center <- 36.0                        # central latitude for China
lon_center <- 105.0                       # longitude compression anchor
lon_scale  <- cos(lat_center * pi / 180) # ≈0.809

compress_lon <- function(lon) (lon - lon_center) * lon_scale + lon_center  #* longitude compression function

prov_coords$X_s  <- compress_lon(prov_coords$X)     #* compressed province-boundary longitude
dash_coords$X_s  <- compress_lon(dash_coords$X)     #* compressed ten-dash-line longitude
dat_map$Lon_s    <- compress_lon(dat_map$Longitude) #* compressed pie-center longitude

xmin_s       <- compress_lon(terra::xmin(ext_china))
xmax_s       <- compress_lon(terra::xmax(ext_china))
china_xlim_s <- compress_lon(c(china_xmin, china_xmax)) #* compressed display longitude range

#* =====Filter China-region data=====

china_ylim <- c(china_ymin, china_ymax)

dat_china <- dat_map |>
  filter(
    Longitude >= china_xmin, Longitude <= china_xmax,
    Latitude  >= china_ymin, Latitude  <= china_ymax
  )

# Keep colors only for geographic categories that actually appear.
colors_map <- color_vec[names(color_vec) %in% pie_cols]

#* =====Pie-label avoidance: iterative circle-repulsion algorithm=====
# Compute non-overlapping positions in the compressed coordinate system (Lon_s, Latitude).
# For each iteration, visit every circle pair; if center distance < r_i + r_j + gap (5% buffer), push them equally along the connecting line.
# Iterate until no overlaps remain or the maximum iteration count is reached.
# After repulsion, record original positions (Lon_s_orig, Lat_orig) for connector lines.

repel_gap <- 0.12  #* Extra gap between circles in degrees to prevent edges from touching.

repel_circles <- function(x, y, r, gap = 0.12, max_iter = 500) {
  n     <- length(x)
  x_new <- x
  y_new <- y
  for (iter in seq_len(max_iter)) {
    moved <- FALSE
    for (i in seq_len(n - 1)) {
      for (j in (i + 1):n) {
        dx      <- x_new[i] - x_new[j]
        dy      <- y_new[i] - y_new[j]
        dist    <- sqrt(dx^2 + dy^2)
        min_d   <- r[i] + r[j] + gap       #* Minimum allowed center distance including buffer gap.
        if (dist < min_d && dist > 1e-9) {
          push    <- (min_d - dist) * 0.55  #* Push 55% of the overlap each time for faster convergence.
          x_new[i] <- x_new[i] + dx / dist * push * 0.5
          y_new[i] <- y_new[i] + dy / dist * push * 0.5
          x_new[j] <- x_new[j] - dx / dist * push * 0.5
          y_new[j] <- y_new[j] - dy / dist * push * 0.5
          moved   <- TRUE
        }
      }
    }
    if (!moved) break
  }
  data.frame(x_repel = x_new, y_repel = y_new)
}

# Compute post-repulsion coordinates.
repelled <- repel_circles(
  x   = dat_china$Lon_s,
  y   = dat_china$Latitude,
  r   = dat_china$radius,
  gap = repel_gap
)

dat_china$Lon_s_orig <- dat_china$Lon_s      #* Save original compressed longitude for connector-line starts.
dat_china$Lat_orig   <- dat_china$Latitude   #* Save original latitude.
dat_china$Lon_s      <- repelled$x_repel     #* Update to post-repulsion compressed longitude.
dat_china$Latitude   <- repelled$y_repel     #* Update to post-repulsion latitude.

message("Finished pie-repulsion calculation.")

#* =====Draw map=====

p <- ggplot() +
  # Base map: DEM color matrix
  annotation_raster(
    color_mat,
    xmin        = xmin_s,                 #* raster left bound (compressed longitude)
    xmax        = xmax_s,                 #* raster right bound (compressed longitude)
    ymin        = terra::ymin(ext_china), #* raster lower bound (latitude unchanged)
    ymax        = terra::ymax(ext_china), #* raster upper bound (latitude unchanged)
    interpolate = TRUE
  ) +
  # Province administrative boundaries (light blue, 50% transparent)
  geom_polygon(
    data      = prov_coords,
    aes(x = X_s, y = Y, group = poly_group), #* Use compressed longitude X_s.
    fill      = "#AED6F1",
    color     = "#5DADE2",
    linewidth = 0.15,
    alpha     = 0.5
  ) +
  # Ten-dash line
  geom_path(
    data      = dash_coords,
    aes(x = X_s, y = Y, group = line_group),
    color     = "#2E86C1",
    linewidth = 0.5,
    alpha     = 0.8
  ) +
  # Repulsion connector lines: draw only when the distance between original and repelled positions is > 0.1 degrees.
  geom_segment(
    data = dat_china |> dplyr::filter(sqrt((Lon_s - Lon_s_orig)^2 + (Latitude - Lat_orig)^2) > 0.1),
    aes(
      x    = Lon_s_orig,  #* connector start: original compressed longitude
      y    = Lat_orig,    #* connector start: original latitude
      xend = Lon_s,       #* connector end: post-repulsion compressed longitude
      yend = Latitude     #* connector end: post-repulsion latitude
    ),
    color     = "#555555",
    linewidth = 0.3,
    linetype  = "dashed",
    alpha     = 0.7
  ) +
  # Small dots at original connector-line positions
  geom_point(
    data = dat_china |> dplyr::filter(sqrt((Lon_s - Lon_s_orig)^2 + (Latitude - Lat_orig)^2) > 0.1),
    aes(x = Lon_s_orig, y = Lat_orig),
    color = "#555555",
    size  = 0.8,
    shape = 16
  ) +
  # Pie charts for province-level geographic-source distributions
  geom_scatterpie(
    data      = dat_china,
    aes(
      x = Lon_s,    #* compressed longitude (province capital)
      y = Latitude, #* latitude (province capital, unchanged)
      r = radius    #* radius: logarithmic sample-size mapping; circular in compressed coordinates
    ),
    cols      = pie_cols, #* geographic category columns for each pie slice
    color     = "white",  #* white pie border
    linewidth = 0.3       #* border width
  ) +
  scale_fill_manual(
    values = colors_map,
    breaks = names(colors_map),
    name   = "Geographic Source"
  ) +
  # Pie-size legend
  geom_scatterpie_legend(
    r = c(
      log10(min(dat_china$Size) + 1)    * r_scale + r_base, #* radius for the minimum sample size
      log10(median(dat_china$Size) + 1) * r_scale + r_base, #* radius for the median sample size
      log10(max(dat_china$Size) + 1)    * r_scale + r_base  #* radius for the maximum sample size
    ),
    x        = compress_lon(76), #* legend x position near original 76 degrees E
    y        = 21,               #* legend y position near the southern edge
    labeller = function(x) round(10^((x - r_base) / r_scale)), #* Back-calculate actual sample size.
    size     = 3,
    n        = 3
  ) +
  # coord_fixed keeps pies circular in compressed coordinates; clip="off" keeps edge pies visible.
  coord_fixed(
    ratio = 1,
    xlim  = china_xlim_s,
    ylim  = china_ylim,
    clip  = "off"
  ) +
  labs(
    title    = "Haplogroup Geographic Source Distribution in Altaic-Speaking Populations",
    subtitle = "DEM: custom palette | Pie radius ~ log10(n+1) | N >= 20 samples per province"
  ) +
  theme_void(base_size = 10) +
  theme(
    plot.title       = element_text(size = 11, face = "bold", hjust = 0.5),
    plot.subtitle    = element_text(size = 8,  hjust = 0.5, color = "grey40"),
    legend.position  = "right",
    legend.key.size  = unit(0.4, "cm"),
    legend.text      = element_text(size = 8),
    plot.margin      = margin(5, 10, 5, 5)
  )

#* =====Write PDF=====

ggsave(
  output_pdf,
  p,
  width  = 20,  #* width 20 cm
  height = 14,  #* height 14 cm
  units  = "cm",
  dpi    = 300
)

message("Map PDF saved: ", output_pdf)
