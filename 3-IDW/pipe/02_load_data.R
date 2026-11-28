# ============================================================
# Step 2: Read TSV/CSV input data
# Output global variables: pts_df (data.frame: lon, lat, value)
#                          data_extent (list: xmin/xmax/ymin/ymax)
# ============================================================

# Read file (auto-handles tab and comma delimiters)
raw_data <- read.table(
  cfg$input$data_file,
  header           = TRUE,
  sep              = cfg$input$separator,
  encoding         = "UTF-8",
  stringsAsFactors = FALSE
)

# Check that required columns exist
required_cols <- c(cfg$input$col_lat, cfg$input$col_lon, cfg$input$col_value)
missing_cols  <- setdiff(required_cols, names(raw_data))
if (length(missing_cols) > 0) {
  stop("[Step 2] Input file missing the following columns: ", paste(missing_cols, collapse = ", "),
       "\n  Actual column names: ", paste(names(raw_data), collapse = ", "))
}

# Extract and standardize column names (downstream scripts uniformly use lon/lat/value)
pts_df <- data.frame(
  lon   = as.numeric(raw_data[[cfg$input$col_lon]]),
  lat   = as.numeric(raw_data[[cfg$input$col_lat]]),
  value = as.numeric(raw_data[[cfg$input$col_value]])
)

# Remove rows with NA
n_raw    <- nrow(pts_df)
pts_df   <- pts_df[complete.cases(pts_df), ]
n_valid  <- nrow(pts_df)

if (n_valid < 4) {
  stop("[Step 2] Fewer than 4 valid data points; interpolation not possible (current: ", n_valid, " points)")
}

# Calculate actual lat/lon extent of data (used for auto extent and IDW search radius)
data_extent <- list(
  xmin = min(pts_df$lon),
  xmax = max(pts_df$lon),
  ymin = min(pts_df$lat),
  ymax = max(pts_df$lat)
)

message("[Step 2] Data loaded successfully")
message("        Valid points: ", n_valid, " (total rows: ", n_raw, ")")
message("        Value range: [", round(min(pts_df$value), 3),
        ", ", round(max(pts_df$value), 3), "]")
message("        Longitude range: [", round(data_extent$xmin, 2),
        ", ", round(data_extent$xmax, 2), "]",
        "  Latitude range: [", round(data_extent$ymin, 2),
        ", ", round(data_extent$ymax, 2), "]")
