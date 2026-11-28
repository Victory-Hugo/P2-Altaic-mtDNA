# ============================================================
# Step 1: Read and validate configuration file conf/config.yaml
# Input:  config_path (absolute path to config file, passed by interpolate_map.R)
# Output global variables: cfg (config list), basedir (absolute project root path)
# ============================================================

library(yaml)

# Read config.yaml
if (!file.exists(config_path)) {
  stop("[Step 1] Config file not found: ", config_path)
}
cfg <- yaml.load_file(config_path)

# ---- Determine project root (basedir) ----
# Prefer the basedir field in config; if absent, infer from config file path
if (!is.null(cfg$basedir) && nchar(cfg$basedir) > 0) {
  basedir <- normalizePath(sub("/$", "", cfg$basedir), mustWork = FALSE)
} else {
  # Fallback: parent of conf/config.yaml is the project root
  basedir <- normalizePath(dirname(dirname(config_path)), mustWork = FALSE)
  warning("[Step 1] basedir not set in config.yaml, auto-inferred as: ", basedir)
}

# ---- Fill in default values (prevent missing fields) ----
if (is.null(cfg$resolution))               cfg$resolution           <- 0.1
if (is.null(cfg$extent$auto))              cfg$extent$auto          <- TRUE
if (is.null(cfg$extent$margin))            cfg$extent$margin        <- 2
if (is.null(cfg$interpolation$method))     cfg$interpolation$method <- "both"
if (is.null(cfg$masking$land_only))        cfg$masking$land_only    <- TRUE
if (is.null(cfg$projection))               cfg$projection           <- "WGS84"
if (is.null(cfg$colors$palette))           cfg$colors$palette       <- "viridis"
if (is.null(cfg$colors$reverse))           cfg$colors$reverse       <- FALSE
if (is.null(cfg$colors$n_colors))          cfg$colors$n_colors      <- 256
if (is.null(cfg$legend$type))              cfg$legend$type          <- "colorbar"
if (is.null(cfg$legend$position))          cfg$legend$position      <- "right"
if (is.null(cfg$legend$breaks))            cfg$legend$breaks        <- 5
if (is.null(cfg$legend$digits))            cfg$legend$digits        <- 2
if (is.null(cfg$legend$bar_height))        cfg$legend$bar_height    <- 2.4
if (is.null(cfg$legend$bar_width))         cfg$legend$bar_width     <- 0.25
if (is.null(cfg$labels$show_points))       cfg$labels$show_points   <- TRUE
if (is.null(cfg$output$width))             cfg$output$width         <- 10
if (is.null(cfg$output$height))            cfg$output$height        <- 7
if (is.null(cfg$output$dpi))               cfg$output$dpi           <- 300
if (is.null(cfg$output$prefix))            cfg$output$prefix        <- ""
if (is.null(cfg$output$batch_file))        cfg$output$batch_file    <- "batch-interpolation.pdf"
if (is.null(cfg$view$use_custom))          cfg$view$use_custom      <- FALSE
if (is.null(cfg$font$family))              cfg$font$family          <- "NotoSansSC"
if (is.null(cfg$font$size_title))          cfg$font$size_title      <- 14
if (is.null(cfg$font$size_axis))           cfg$font$size_axis       <- 10
if (is.null(cfg$font$size_legend))         cfg$font$size_legend     <- 9
if (is.null(cfg$boundary$color))           cfg$boundary$color       <- "black"
if (is.null(cfg$boundary$linewidth))       cfg$boundary$linewidth   <- 0.3
if (is.null(cfg$boundary$linetype))        cfg$boundary$linetype    <- "solid"
if (is.null(cfg$boundary$fill))            cfg$boundary$fill        <- "transparent"
if (is.null(cfg$boundary$alpha))           cfg$boundary$alpha       <- 1.0
if (is.null(cfg$colors$alpha))             cfg$colors$alpha         <- 1.0
# Background basemap default values
if (is.null(cfg$background$enabled))          cfg$background$enabled          <- FALSE
if (is.null(cfg$background$saturation))       cfg$background$saturation       <- 1.0
if (is.null(cfg$background$interp_alpha))     cfg$background$interp_alpha     <- 1.0
# downsample_factor: NULL means auto-calculate
# tif_file path resolution (convert to absolute path when non-NULL)
if (!is.null(cfg$background$tif_file) && nchar(cfg$background$tif_file) > 0) {
  cfg$background$tif_file <- if (grepl("^/", cfg$background$tif_file)) {
    cfg$background$tif_file
  } else {
    file.path(basedir, cfg$background$tif_file)
  }
}
# Kriging variogram fitting specific default values
kc <- cfg$interpolation$kriging
if (is.null(kc$fit_variogram))  cfg$interpolation$kriging$fit_variogram  <- TRUE
if (is.null(kc$model))          cfg$interpolation$kriging$model          <- "Sph"
if (is.null(kc$nugget))         cfg$interpolation$kriging$nugget         <- 0
if (is.null(kc$psill))          cfg$interpolation$kriging$psill          <- 1.0
if (is.null(kc$lag_dist))       cfg$interpolation$kriging$lag_dist       <- NULL
if (is.null(kc$n_lags))         cfg$interpolation$kriging$n_lags         <- 15
if (is.null(kc$direction))      cfg$interpolation$kriging$direction      <- 0
if (is.null(kc$tolerance))      cfg$interpolation$kriging$tolerance      <- 90
if (is.null(kc$cross_validate)) cfg$interpolation$kriging$cross_validate <- FALSE
rm(kc)

# ---- Convert relative paths to absolute paths (all relative to basedir) ----
if (is.null(cfg$input$list_file)) {
  stop("[Step 1] config.yaml missing input.list_file; please specify input file list")
}
cfg$input$list_file <- if (grepl("^/", cfg$input$list_file)) {
  cfg$input$list_file
} else {
  file.path(basedir, cfg$input$list_file)
}
cfg$masking$shapefile <- file.path(basedir, cfg$masking$shapefile)
cfg$output_dir        <- file.path(basedir, cfg$output$dir)
cfg$output_pdf        <- file.path(cfg$output_dir, cfg$output$batch_file)

# ---- Ensure output directory exists ----
dir.create(cfg$output_dir, showWarnings = FALSE, recursive = TRUE)

# ---- Validate file existence ----
if (!file.exists(cfg$input$list_file)) {
  stop("[Step 1] Input file list not found: ", cfg$input$list_file)
}
if (!file.exists(cfg$masking$shapefile)) {
  stop("[Step 1] Shapefile not found: ", cfg$masking$shapefile)
}

# ---- Read batch input file list ----
input_lines <- readLines(cfg$input$list_file, warn = FALSE, encoding = "UTF-8")
input_lines <- trimws(input_lines)
input_lines <- input_lines[nchar(input_lines) > 0]
if (length(input_lines) == 0) {
  stop("[Step 1] Input file list is empty: ", cfg$input$list_file)
}

cfg$input$file_list <- vapply(
  input_lines,
  function(x) {
    if (grepl("^/", x)) x else file.path(basedir, x)
  },
  character(1)
)

missing_files <- cfg$input$file_list[!file.exists(cfg$input$file_list)]
if (length(missing_files) > 0) {
  stop("[Step 1] The following input files do not exist:\n  ", paste(missing_files, collapse = "\n  "))
}

message("[Step 1] Configuration loaded successfully")
message("        basedir     : ", basedir)
message("        Input files : ", length(cfg$input$file_list))
message("        Method      : ", cfg$interpolation$method,
        "  Resolution: ", cfg$resolution, "deg",
        "  Projection: ",  cfg$projection)
message("        Auto extent : ", cfg$extent$auto)
