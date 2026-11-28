# ============================================================
# Step 3: Prepare spatial objects
# Output global variables:
#   ext_xmin/ext_xmax/ext_ymin/ext_ymax (interpolation extent)
#   r_template  (SpatRaster blank grid template)
#   region_sf   (sf polygon, cropped country boundaries for plotting)
#   land_mask   (sf union polygon, for clipping reference)
#   land_vect   (terra SpatVector, for mask() use)
# ============================================================

library(sf)
library(terra)

# Disable S2 spherical geometry (this shapefile has self-intersecting edges; st_crop errors in S2 mode)
sf_use_s2(FALSE)

# ---- 3.1 Determine interpolation extent ----
if (isTRUE(cfg$extent$auto)) {
  mg       <- cfg$extent$margin
  ext_xmin <- data_extent$xmin - mg
  ext_xmax <- data_extent$xmax + mg
  ext_ymin <- data_extent$ymin - mg
  ext_ymax <- data_extent$ymax + mg
} else {
  ext_xmin <- cfg$extent$xmin
  ext_xmax <- cfg$extent$xmax
  ext_ymin <- cfg$extent$ymin
  ext_ymax <- cfg$extent$ymax
}

# Clip extent to valid lat/lon range
ext_xmin <- max(ext_xmin, -180)
ext_xmax <- min(ext_xmax,  180)
ext_ymin <- max(ext_ymin,  -90)
ext_ymax <- min(ext_ymax,   90)

message("[Step 3] Interpolation extent: lon [", round(ext_xmin, 2), ", ", round(ext_xmax, 2),
        "]  lat [", round(ext_ymin, 2), ", ", round(ext_ymax, 2), "]")

# ---- 3.2 Create interpolation grid template (SpatRaster) ----
# Use extent.grid_ncols/grid_nrows if specified (corresponds to Surfer's Nodes setting)
# Otherwise use top-level resolution
use_nodes <- !is.null(cfg$extent$grid_ncols) && !is.null(cfg$extent$grid_nrows)

if (use_nodes) {
  r_template <- rast(
    xmin  = ext_xmin, xmax = ext_xmax,
    ymin  = ext_ymin, ymax = ext_ymax,
    nrows = as.integer(cfg$extent$grid_nrows),
    ncols = as.integer(cfg$extent$grid_ncols),
    crs   = "EPSG:4326"
  )
  grid_info <- paste0(cfg$extent$grid_nrows, " rows x ", cfg$extent$grid_ncols,
                      " cols (node mode, X spacing=",
                      round((ext_xmax - ext_xmin) / cfg$extent$grid_ncols, 4), "deg, Y spacing=",
                      round((ext_ymax - ext_ymin) / cfg$extent$grid_nrows, 4), "deg)")
} else {
  r_template <- rast(
    xmin       = ext_xmin, xmax = ext_xmax,
    ymin       = ext_ymin, ymax = ext_ymax,
    resolution = cfg$resolution,
    crs        = "EPSG:4326"
  )
  grid_info <- paste0(nrow(r_template), " rows x ", ncol(r_template),
                      " cols (resolution ", cfg$resolution, "deg)")
}
values(r_template) <- NA  # Fill with NA as empty placeholder

message("[Step 3] Grid template: ", grid_info, " (", ncell(r_template), " cells total)")

# ---- 3.3 Read Shapefile and crop to interpolation extent ----
message("[Step 3] Reading Shapefile...")
world_sf <- st_read(cfg$masking$shapefile, quiet = TRUE)

# Build target extent bbox (slightly expanded by 0.1 degrees to prevent boundary clipping errors)
bbox_sf <- st_bbox(
  c(xmin = ext_xmin - 0.1, xmax = ext_xmax + 0.1,
    ymin = ext_ymin - 0.1, ymax = ext_ymax + 0.1),
  crs = st_crs(4326)
)
region_sf <- suppressWarnings(st_crop(world_sf, bbox_sf))

if (nrow(region_sf) == 0) {
  stop("[Step 3] No country/region polygons found within specified extent; check shapefile and extent settings")
}

# ---- 3.4 Build land mask (merge all polygons into single land polygon) ----
land_mask <- suppressWarnings(st_union(region_sf))  # sf format, for plotting reference
land_vect <- vect(land_mask)                          # terra SpatVector, for mask() use

message("[Step 3] Spatial preparation complete; ", nrow(region_sf), " country/region polygon(s) within extent")
