# ============================================================
# Step 5: Plot map and return plot objects
# Supports two plot types:
#   contour - filled contour map (Surfer style, smooth color bands)
#   raster  - pixel grid map (each grid cell rendered as a square color block)
# ============================================================

library(ggplot2)
library(viridisLite)
library(sf)
library(terra)

# ---- 5.1 Check font ----
if (is.null(cfg$font$family) || nchar(cfg$font$family) == 0) {
  cfg$font$family <- "sans"
}
if (!is.null(cfg$font$path) && nchar(cfg$font$path) > 0 && !file.exists(cfg$font$path)) {
  warning("[Step 5] Specified font file not found; will search system fonts by name: ", cfg$font$family)
}

# ---- 5.2 Determine view extent (map display range) ----
if (isTRUE(cfg$view$use_custom)) {
  xlim_view <- c(cfg$view$xmin, cfg$view$xmax)
  ylim_view <- c(cfg$view$ymin, cfg$view$ymax)
} else {
  xlim_view <- c(ext_xmin, ext_xmax)
  ylim_view <- c(ext_ymin, ext_ymax)
}

# ---- 5.3 Determine target CRS ----
if (toupper(cfg$projection) == "AEQD") {
  target_crs <- sprintf(
    "+proj=aeqd +lat_0=%s +lon_0=%s +x_0=0 +y_0=0 +datum=WGS84 +units=m +no_defs",
    cfg$aeqd$lat0, cfg$aeqd$lon0
  )
  message("[Step 5] Using projection: Azimuthal Equidistant (",
          cfg$aeqd$lat0, "N, ", cfg$aeqd$lon0, "E)")
} else {
  target_crs <- "EPSG:4326"
  message("[Step 5] Using projection: WGS84 (EPSG:4326)")
}

# ---- 5.4 Read plot configuration (fill in defaults) ----
plot_type          <- if (!is.null(cfg$colors$plot_type))        cfg$colors$plot_type        else "contour"
n_levels           <- if (!is.null(cfg$colors$n_levels))         cfg$colors$n_levels         else 12
show_lines         <- if (!is.null(cfg$colors$show_contour_lines)) cfg$colors$show_contour_lines else FALSE
contour_color      <- if (!is.null(cfg$colors$contour_color))    cfg$colors$contour_color    else "black"
contour_linewidth  <- if (!is.null(cfg$colors$contour_linewidth)) cfg$colors$contour_linewidth else 0.2
legend_breaks      <- max(2, as.integer(cfg$legend$breaks))
legend_digits      <- max(0, as.integer(cfg$legend$digits))

# ---- 5.5 Generate color palette vector ----
make_colors <- function(n) {
  dir_val <- ifelse(isTRUE(cfg$colors$reverse), -1, 1)
  if (!is.null(cfg$colors$custom)) {
    # Custom colors: interpolate to n colors using colorRampPalette
    colorRampPalette(unlist(cfg$colors$custom))(n)
  } else {
    switch(
      cfg$colors$palette,
      "viridis"  = viridis( n, direction = dir_val),
      "plasma"   = plasma(  n, direction = dir_val),
      "magma"    = magma(   n, direction = dir_val),
      "inferno"  = inferno( n, direction = dir_val),
      "cividis"  = cividis( n, direction = dir_val),
      viridis(n, direction = dir_val)
    )
  }
}

# ---- 5.6 Common theme ----
map_theme <- theme_bw(
  base_family = cfg$font$family,
  base_size   = cfg$font$size_axis
) + theme(
  plot.title       = element_text(size = max(6, cfg$font$size_title - 2), hjust = 0.5,
                                  family = cfg$font$family),
  plot.subtitle    = element_text(hjust = 0.5, family = cfg$font$family),
  legend.position  = cfg$legend$position,
  legend.title     = element_text(size = max(5, cfg$font$size_legend - 1), family = cfg$font$family),
  legend.text      = element_text(size = max(5, cfg$font$size_legend - 2), family = cfg$font$family),
  legend.margin    = margin(0, 0, 0, 0),
  legend.box.margin = margin(0, 0, 0, 0),
  legend.spacing.x = grid::unit(0.5, "mm"),
  legend.spacing.y = grid::unit(0.5, "mm"),
  axis.text        = element_text(size = max(5, cfg$font$size_axis - 2), family = cfg$font$family),
  axis.title       = element_text(size = max(5, cfg$font$size_axis - 1),  family = cfg$font$family),
  plot.margin      = margin(1, 1, 1, 1, "mm"),
  panel.grid.major = element_blank(),
  panel.grid.minor = element_blank()
)

# ---- 5.7a TIF basemap preprocessing (with two-level cache) ----
# Executed once outside draw_map(); reused across IDW/Kriging and multiple input files

.hash_string <- function(s) {
  tmp <- tempfile()
  on.exit(unlink(tmp))
  writeLines(s, tmp)
  tools::md5sum(tmp)[[1]]
}

if (!exists(".geo_tif_cache", envir = .GlobalEnv)) {
  assign(".geo_tif_cache", new.env(parent = emptyenv()), envir = .GlobalEnv)
}

tif_annotation <- NULL
if (isTRUE(cfg$background$enabled) &&
    !is.null(cfg$background$tif_file) &&
    nchar(cfg$background$tif_file) > 0 &&
    file.exists(cfg$background$tif_file)) {

  tif_file_path <- cfg$background$tif_file
  cfg_factor    <- cfg$background$downsample_factor
  factor_key    <- if (!is.null(cfg_factor) && !is.na(cfg_factor) &&
                       as.integer(cfg_factor) >= 1L) {
    as.character(as.integer(cfg_factor))
  } else {
    paste0("auto_", cfg$output$width, "x", cfg$output$height, "@", cfg$output$dpi)
  }

  cache_key <- paste(
    tif_file_path,
    as.numeric(file.mtime(tif_file_path)),
    file.size(tif_file_path),
    xlim_view[1], xlim_view[2],
    ylim_view[1], ylim_view[2],
    cfg$background$saturation,
    factor_key,
    sep = "|"
  )
  cache_hash <- .hash_string(cache_key)
  cache_env  <- get(".geo_tif_cache", envir = .GlobalEnv)
  cache_file <- file.path(tmp_dir, paste0("tif_", cache_hash, ".rds"))

  if (exists(cache_hash, envir = cache_env)) {
    tif_annotation <- get(cache_hash, envir = cache_env)
    message("[Step 5] TIF basemap cache hit (memory): hash=", substr(cache_hash, 1, 8))
  } else if (file.exists(cache_file)) {
    tif_annotation <- readRDS(cache_file)
    assign(cache_hash, tif_annotation, envir = cache_env)
    message("[Step 5] TIF basemap cache hit (disk): ", cache_file)
  } else {
    message("[Step 5] Processing TIF basemap (first run or settings changed)...")
    tif_rast <- terra::rast(tif_file_path)
    tif_crop <- terra::crop(
      tif_rast,
      terra::ext(xlim_view[1], xlim_view[2], ylim_view[1], ylim_view[2])
    )

    agg_factor <- if (!is.null(cfg_factor) && !is.na(cfg_factor) &&
                      as.integer(cfg_factor) >= 1L) {
      as.integer(cfg_factor)
    } else {
      target_nc <- round(cfg$output$width  * cfg$output$dpi)
      target_nr <- round(cfg$output$height * cfg$output$dpi)
      agg_x <- max(1L, floor(ncol(tif_crop) / target_nc))
      agg_y <- max(1L, floor(nrow(tif_crop) / target_nr))
      max(agg_x, agg_y)
    }
    orig_nc <- ncol(tif_crop); orig_nr <- nrow(tif_crop)
    if (agg_factor > 1L) {
      tif_crop <- terra::aggregate(tif_crop, fact = agg_factor, fun = "mean")
      message("[Step 5] TIF basemap downsampled: original ", orig_nc, "x", orig_nr,
              " -> factor ", agg_factor,
              " -> ", ncol(tif_crop), "x", nrow(tif_crop))
    }

    nr  <- nrow(tif_crop)
    nc  <- ncol(tif_crop)
    rv  <- matrix(terra::values(tif_crop[[1]]), nr, nc, byrow = TRUE) / 255
    gv  <- matrix(terra::values(tif_crop[[2]]), nr, nc, byrow = TRUE) / 255
    bv  <- matrix(terra::values(tif_crop[[3]]), nr, nc, byrow = TRUE) / 255

    na_px <- is.na(rv) | is.na(gv) | is.na(bv)
    rv[na_px] <- 0; gv[na_px] <- 0; bv[na_px] <- 0

    sat <- if (!is.null(cfg$background$saturation)) cfg$background$saturation else 1.0
    if (abs(sat - 1.0) > 0.001) {
      rgb_mat  <- rbind(as.vector(rv), as.vector(gv), as.vector(bv))
      # maxColorValue=1: rv/gv/bv already normalized to [0,1]; must be specified explicitly,
      # otherwise the default of 255 will turn the entire image black
      hsv_mat  <- grDevices::rgb2hsv(rgb_mat, maxColorValue = 1)
      hsv_mat[2, ] <- pmin(1, pmax(0, hsv_mat[2, ] * sat))
      new_rgb  <- grDevices::col2rgb(
                    grDevices::hsv(hsv_mat[1, ], hsv_mat[2, ], hsv_mat[3, ])
                  ) / 255
      rv <- matrix(new_rgb[1, ], nr, nc)
      gv <- matrix(new_rgb[2, ], nr, nc)
      bv <- matrix(new_rgb[3, ], nr, nc)
    }

    rv[na_px] <- 1; gv[na_px] <- 1; bv[na_px] <- 1

    rgb_array  <- array(c(rv, gv, bv), dim = c(nr, nc, 3))
    raster_img <- grDevices::as.raster(rgb_array)
    # annotation_raster has coordinate transformation issues under coord_sf;
    # use annotation_custom + rasterGrob instead
    # xmin/xmax/ymin/ymax = -Inf/Inf fills the entire panel viewport (coord_sf already clips to xlim/ylim)
    tif_grob <- grid::rasterGrob(
      raster_img,
      width       = grid::unit(1, "npc"),
      height      = grid::unit(1, "npc"),
      interpolate = TRUE
    )
    tif_annotation <- ggplot2::annotation_custom(
      tif_grob,
      xmin = -Inf, xmax = Inf,
      ymin = -Inf, ymax = Inf
    )
    message("[Step 5] TIF basemap loaded: final ", nr, " rows x ", nc, " cols",
            if (abs(sat - 1.0) > 0.001) paste0("  saturation x", sat) else "")

    saveRDS(tif_annotation, cache_file)
    assign(cache_hash, tif_annotation, envir = cache_env)
    message("[Step 5] TIF basemap cached to disk: ", cache_file)
  }
}

# ---- 5.7 Core drawing function (shared by IDW and Kriging) ----
draw_map <- function(raster_result, panel_title = NULL) {

  # Convert SpatRaster to full grid data.frame
  # contour mode must keep NA rows (ensure grid completeness); raster mode can drop NA
  rdf_full <- as.data.frame(raster_result, xy = TRUE)
  names(rdf_full) <- c("lon", "lat", "value")

  rdf_valid <- rdf_full[!is.na(rdf_full$value), ]
  if (nrow(rdf_valid) == 0) {
    warning("[Step 5] No valid values in interpolation result; skipping plot")
    return(NULL)
  }

  val_range <- range(rdf_valid$value, na.rm = TRUE)
  bnd       <- cfg$boundary

  # When linewidth=0, ggplot2 still renders a hairline; set color to NA to fully hide it
  bnd_color <- if (!is.null(bnd$linewidth) && as.numeric(bnd$linewidth) == 0) {
    NA
  } else {
    bnd$color
  }

  # Merge boundary.alpha into the color itself (don't pass alpha= to geom_sf)
  # Reason: geom_sf(fill="transparent", alpha=X) renders transparent fill as opaque white,
  # covering the interpolation layer
  bnd_alpha      <- if (!is.null(bnd$alpha)) as.numeric(bnd$alpha) else 1.0
  bnd_fill_final <- if (is.na(bnd$fill) || bnd$fill == "transparent") {
    "transparent"
  } else {
    scales::alpha(bnd$fill, bnd_alpha)
  }
  bnd_color_final <- if (is.na(bnd_color)) NA else scales::alpha(bnd_color, bnd_alpha)

  legend_values <- seq(val_range[1], val_range[2], length.out = legend_breaks)
  legend_labels <- formatC(legend_values, format = "f", digits = legend_digits)
  legend_guide  <- guide_colorbar(
    barheight = grid::unit(cfg$legend$bar_height, "cm"),
    barwidth  = grid::unit(cfg$legend$bar_width, "cm"),
    ticks     = TRUE
  )

  title_text <- if (!is.null(panel_title) && nchar(panel_title) > 0) {
    panel_title
  } else if (!is.null(cfg$labels$title) && nchar(cfg$labels$title) > 0) {
    cfg$labels$title
  } else {
    NULL
  }

  # Common layers: boundary lines + CRS + annotations + theme
  base_layers <- list(
    geom_sf(
      data        = region_sf,
      fill        = bnd_fill_final,
      color       = bnd_color_final,
      linewidth   = bnd$linewidth,
      linetype    = bnd$linetype,
      inherit.aes = FALSE
    ),
    coord_sf(crs = target_crs, xlim = xlim_view, ylim = ylim_view, expand = FALSE),
    labs(
      title    = title_text,
      subtitle = if (!is.null(cfg$labels$subtitle) && nchar(cfg$labels$subtitle) > 0) cfg$labels$subtitle else NULL,
      x        = if (!is.null(cfg$labels$x_axis)   && nchar(cfg$labels$x_axis)   > 0) cfg$labels$x_axis   else NULL,
      y        = if (!is.null(cfg$labels$y_axis)   && nchar(cfg$labels$y_axis)   > 0) cfg$labels$y_axis   else NULL
    ),
    map_theme
  )

  interp_alpha <- if (!is.null(cfg$colors$alpha)) cfg$colors$alpha else 1.0

  # ---- Branch: filled contour or pixel grid ----
  # Layer order (bottom to top): TIF basemap -> interpolation color band -> SHP boundary -> data points
  if (plot_type == "contour") {
    # Evenly spaced breakpoints (consistent with Surfer's equal-interval contour lines)
    breaks <- seq(val_range[1], val_range[2], length.out = n_levels + 1)
    p <- ggplot(rdf_full, aes(x = lon, y = lat))

    if (!is.null(tif_annotation)) p <- p + tif_annotation

    p <- p +
      geom_contour_filled(
        aes(z = value, fill = after_stat(level_mid)),
        breaks  = breaks,
        alpha   = interp_alpha,
        na.rm   = TRUE
      ) +
      scale_fill_gradientn(
        colors = make_colors(cfg$colors$n_colors),
        name   = cfg$labels$legend,
        limits = val_range,
        breaks = legend_values,
        labels = legend_labels,
        oob    = scales::squish,
        guide  = legend_guide
      )

    if (isTRUE(show_lines)) {
      p <- p + geom_contour(
        aes(z = value),
        breaks    = breaks,
        color     = contour_color,
        linewidth = contour_linewidth,
        na.rm     = TRUE
      )
    }

  } else {
    p <- ggplot(rdf_valid, aes(x = lon, y = lat))

    if (!is.null(tif_annotation)) p <- p + tif_annotation

    p <- p +
      geom_tile(aes(fill = value), alpha = interp_alpha) +
      scale_fill_gradientn(
        colors = make_colors(cfg$colors$n_colors),
        name   = cfg$labels$legend,
        limits = val_range,
        breaks = legend_values,
        labels = legend_labels,
        oob    = scales::squish,
        guide  = legend_guide
      )
  }

  # Add common layers (SHP boundary on top of interpolation)
  p <- p + base_layers

  # Add original data points (optional, topmost layer)
  if (isTRUE(cfg$labels$show_points)) {
    pt_fill   <- if (!is.null(cfg$labels$point_fill))   cfg$labels$point_fill   else "black"
    pt_stroke <- if (!is.null(cfg$labels$point_stroke)) cfg$labels$point_stroke else 0.3
    p <- p + geom_point(
      data        = pts_df,
      aes(x = lon, y = lat),
      color       = cfg$labels$point_color,
      size        = cfg$labels$point_size,
      shape       = cfg$labels$point_shape,
      fill        = pt_fill,
      stroke      = pt_stroke,
      inherit.aes = FALSE
    )
  }

  p
}

# ---- 5.8 Collect IDW plots ----
plot_items <- list()

if (exists("r_idw")) {
  message("[Step 5] Plotting IDW map (", plot_type, " mode)...")
  p_idw <- draw_map(r_idw, paste0(current_input_label, " - IDW"))
  if (!is.null(p_idw)) {
    plot_items[[length(plot_items) + 1]] <- p_idw
  }
}

# ---- 5.9 Collect Kriging plots ----
if (exists("r_kriging")) {
  message("[Step 5] Plotting Kriging map (", plot_type, " mode)...")
  p_krig <- draw_map(r_kriging, paste0(current_input_label, " - Kriging"))
  if (!is.null(p_krig)) {
    plot_items[[length(plot_items) + 1]] <- p_krig
  }
}
