#!/usr/bin/env Rscript
# ============================================================
# Geospatial Interpolation Pipeline R Entry Point
# Called by pipe/interpolate_map.sh; not recommended to run directly
#
# Usage (called by shell script):
#   /usr/bin/Rscript pipe/interpolate_map.R <config_path>
# ============================================================

# ---- Determine pipe/ directory (for sourcing step modules) ----
.self_args <- commandArgs(trailingOnly = FALSE)
.file_flag <- grep("--file=", .self_args, value = TRUE)
pipe_dir   <- if (length(.file_flag) > 0) {
  dirname(normalizePath(sub("--file=", "", .file_flag[1])))
} else {
  getwd()
}

# ---- Get config file path (from command-line arguments) ----
args <- commandArgs(trailingOnly = TRUE)
if (length(args) >= 1) {
  config_path <- normalizePath(args[1], mustWork = FALSE)
} else {
  # Fallback to conf/config.yaml one level above pipe/ when no argument provided
  config_path <- file.path(dirname(pipe_dir), "conf", "config.yaml")
  message("[Main] No config file specified; using default path: ", config_path)
}

# ---- Step 1: Load configuration ----
source(file.path(pipe_dir, "01_load_config.R"))

tmp_dir <- file.path(dirname(pipe_dir), "tmp")
dir.create(tmp_dir, showWarnings = FALSE, recursive = TRUE)

method <- tolower(cfg$interpolation$method)

if (!method %in% c("idw", "kriging", "both")) {
  stop("[Main] Invalid interpolation.method value: '", method,
       "'; please use 'idw', 'kriging', or 'both'")
}

# ---- Process each input file and collect plots ----
all_plots <- list()

for (input_file in cfg$input$file_list) {
  current_input_file  <- input_file
  current_input_label <- basename(input_file)
  cfg$input$data_file <- input_file

  message("=================================================")
  message("  Processing input file: ", current_input_label)
  message("  File path: ", current_input_file)
  message("=================================================")

  # Clean up intermediate variables from previous input file to avoid cross-file contamination
  cleanup_vars <- c(
    "raw_data", "pts_df", "data_extent", "ext_xmin", "ext_xmax", "ext_ymin", "ext_ymax",
    "r_template", "world_sf", "bbox_sf", "region_sf", "land_mask", "land_vect",
    "r_idw_raw", "r_idw", "r_krig_raw", "r_kriging", "plot_items"
  )
  rm(list = intersect(cleanup_vars, ls()))

  # ---- Step 2: Load input data ----
  source(file.path(pipe_dir, "02_load_data.R"))

  # ---- Step 3: Prepare spatial objects (grid, shapefile, land mask) ----
  source(file.path(pipe_dir, "03_prepare_spatial.R"))

  # ---- Step 4: Run interpolation ----
  if (method %in% c("idw", "both")) {
    source(file.path(pipe_dir, "04_interpolate_idw.R"))
  }
  if (method %in% c("kriging", "both")) {
    source(file.path(pipe_dir, "05_interpolate_kriging.R"))
  }

  # ---- Step 5: Build plot objects ----
  source(file.path(pipe_dir, "06_plot_map.R"))

  if (exists("plot_items") && length(plot_items) > 0) {
    all_plots <- c(all_plots, plot_items)
  }
}

if (length(all_plots) == 0) {
  stop("[Main] No plots were generated; check input data and interpolation results")
}

# ---- Output batch multi-page PDF ----
if (!requireNamespace("gridExtra", quietly = TRUE)) {
  stop("[Main] Missing R package gridExtra; please install it before running")
}

plots_per_page <- 8
n_pages <- ceiling(length(all_plots) / plots_per_page)

grDevices::cairo_pdf(
  filename = cfg$output_pdf,
  width    = cfg$output$width,
  height   = cfg$output$height,
  family   = cfg$font$family
)
for (page_i in seq_len(n_pages)) {
  idx_start <- (page_i - 1) * plots_per_page + 1
  idx_end   <- min(page_i * plots_per_page, length(all_plots))
  page_plots <- all_plots[idx_start:idx_end]
  page_ncol <- min(2, length(page_plots))
  page_nrow <- ceiling(length(page_plots) / page_ncol)
  page_grob <- gridExtra::arrangeGrob(grobs = page_plots, ncol = page_ncol, nrow = page_nrow)
  if (page_i > 1) {
    grid::grid.newpage()
  }
  grid::grid.draw(page_grob)
}
grDevices::dev.off()

message("[Main] Batch PDF saved: ", cfg$output_pdf)
message("[Main] Plot panels: ", length(all_plots), "  Pages: ", n_pages)

message("=================================================")
message("  Pipeline completed! Output directory: ", cfg$output_dir)
message("=================================================")
