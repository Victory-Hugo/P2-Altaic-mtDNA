# ============================================================
# Step 4a: Inverse Distance Weighting interpolation (IDW)
# Implemented using terra::interpIDW()
# Output global variable: r_idw (SpatRaster, land-masked)
# ============================================================

library(terra)

idw_cfg <- cfg$interpolation$idw

# ---- 4a.1 Determine search radius ----
# When radius is null, auto-set to 1/3 of the data extent diagonal distance
if (is.null(idw_cfg$radius)) {
  diag_dist     <- sqrt((data_extent$xmax - data_extent$xmin)^2 +
                        (data_extent$ymax - data_extent$ymin)^2)
  search_radius <- diag_dist / 3
  message("[Step 4a] Auto search radius: ", round(search_radius, 2), "deg")
} else {
  search_radius <- idw_cfg$radius
  message("[Step 4a] Using configured search radius: ", search_radius, "deg")
}

# ---- 4a.2 Build point matrix (interpIDW requires a 3-column matrix: x, y, value) ----
pts_matrix <- as.matrix(pts_df[, c("lon", "lat", "value")])

# ---- 4a.3 Perform IDW interpolation ----
message("[Step 4a] Running IDW interpolation (power: ", idw_cfg$power, ")...")
r_idw_raw <- interpIDW(
  x         = r_template,
  y         = pts_matrix,
  radius    = search_radius,
  power     = idw_cfg$power,
  minPoints = idw_cfg$min_points,
  fill      = NA             # Set to NA when no points within search radius
)
names(r_idw_raw) <- "value"  # Standardize layer name

# ---- 4a.4 Land mask clipping (optional) ----
if (isTRUE(cfg$masking$land_only)) {
  r_idw <- mask(r_idw_raw, land_vect)
  message("[Step 4a] Clipped to land areas")
} else {
  r_idw <- r_idw_raw
}

# Count valid cells
n_valid <- sum(!is.na(values(r_idw)))
val_min <- round(global(r_idw, "min", na.rm = TRUE)[[1]], 3)
val_max <- round(global(r_idw, "max", na.rm = TRUE)[[1]], 3)

message("[Step 4a] IDW interpolation complete")
message("        Valid cells: ", n_valid, "  Value range: [", val_min, ", ", val_max, "]")
