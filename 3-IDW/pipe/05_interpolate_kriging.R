# ============================================================
# Step 4b: Kriging interpolation (Ordinary Kriging)
# Corresponds to Surfer's Point Kriging with drift term None (i.e., Ordinary Kriging: value~1)
# Search neighborhood: all data points (no nmax restriction)
# Output global variable: r_kriging (SpatRaster, land-masked)
# ============================================================

if (!requireNamespace("gstat", quietly = TRUE)) {
  message("[Step 4b] Installing gstat package...")
  install.packages("gstat", repos = "https://cloud.r-project.org", quiet = TRUE)
}
library(gstat)
library(sf)
library(terra)

krig_cfg <- cfg$interpolation$kriging

# ---- 4b.1 Convert data points to sf spatial object ----
pts_sf <- st_as_sf(pts_df, coords = c("lon", "lat"), crs = 4326, remove = FALSE)

# ---- 4b.2 Compute experimental variogram ----
# Note: gstat::variogram() uses spherical distance for EPSG:4326 geographic coordinates (units: km),
# while Surfer's lag_dist is in degrees. Conversion: 1 deg ~ 111.32 km (equator);
# average near lat ~35°N for China region is approximately 111.32 km/deg.
DEG_TO_KM <- 111.32  # Degree to km conversion factor (approximate)

lag_dist_deg <- if (!is.null(krig_cfg$lag_dist)) {
  krig_cfg$lag_dist
} else {
  diag_deg <- sqrt((data_extent$xmax - data_extent$xmin)^2 +
                   (data_extent$ymax - data_extent$ymin)^2)
  round(diag_deg / (krig_cfg$n_lags * 2), 4)
}
lag_dist_km  <- lag_dist_deg * DEG_TO_KM
cutoff_km    <- lag_dist_km * krig_cfg$n_lags

# tolerance=90deg -> omnidirectional (isotropic), equivalent to Surfer Direction=0, Tolerance=90
# gstat::variogram without alpha defaults to omnidirectional; with alpha+tol.hor=90 achieves the same
sample_vgm <- variogram(
  value ~ 1,
  data   = pts_sf,
  width  = lag_dist_km,
  cutoff = cutoff_km
)

if (NROW(sample_vgm) == 0) {
  stop("[Step 4b] Experimental variogram is empty -- lag distance too small or too few data points. ",
       "Please increase kriging.lag_dist (current: ", lag_dist_deg, "deg = ", round(lag_dist_km, 1), " km).")
}

message("[Step 4b] Experimental variogram: lag_dist=", lag_dist_deg, "deg (", round(lag_dist_km, 1),
        " km)  n_lags=", krig_cfg$n_lags,
        "  max_dist=", round(cutoff_km, 1), " km  valid_lags=", NROW(sample_vgm))

# ---- 4b.3 Define and fit variogram model ----
# "Lin" linear model maps to gstat's Pow model (power=1):
#   gamma(h) = nugget + psill * h^1 = nugget + slope * h
# Nugget effect fixed to 0 (as configured); only slope psill is fitted
# Other models (Sph/Exp/Gau) use the corresponding string and auto-fit psill and range

is_linear <- toupper(krig_cfg$model) == "LIN"

if (is_linear) {
  # Linear variogram: gamma(h) = nugget + slope * h
  # Implemented in gstat using Pow model (power=1): gamma(h) = nugget + psill * h^1
  # Note: sample_vgm distance units are km (gstat spherical distance)
  # Fit slope using weighted OLS (weight = number of pairs np per lag)
  if (isTRUE(krig_cfg$fit_variogram)) {
    if (krig_cfg$nugget == 0) {
      # Force through origin: slope = sum(np * gamma * h) / sum(np * h^2)
      w      <- sample_vgm$np
      slope  <- sum(w * sample_vgm$gamma * sample_vgm$dist) /
                sum(w * sample_vgm$dist^2)
    } else {
      # Allow intercept (nugget estimated from intercept)
      lm_fit <- lm(gamma ~ dist, data = sample_vgm, weights = np)
      slope  <- coef(lm_fit)[["dist"]]
    }
    if (is.na(slope) || slope <= 0) {
      slope <- max(sample_vgm$gamma) / max(sample_vgm$dist)
      warning("[Step 4b] OLS slope estimate anomalous; using gamma_max/h_max as slope")
    }
    message("[Step 4b] Linear variogram (Power=1) OLS fit: slope=",
            round(slope, 6), "/km  nugget=", krig_cfg$nugget)
  } else {
    # Manual parameters: psill used directly as slope
    slope <- krig_cfg$psill
    message("[Step 4b] Linear variogram (Power=1) manual slope=", slope,
            "  nugget=", krig_cfg$nugget)
  }

  # Build gstat Pow(power=1) variogram object
  vgm_model <- vgm(psill  = slope,
                   model  = "Pow",
                   range  = 1.0,            # power=1 represents linear
                   nugget = krig_cfg$nugget)

} else {
  # Bounded models (spherical/exponential/Gaussian): derive initial parameters from data then fit
  data_var   <- var(pts_df$value)
  data_diag  <- sqrt((data_extent$xmax - data_extent$xmin)^2 +
                     (data_extent$ymax - data_extent$ymin)^2)
  init_vgm   <- vgm(psill  = data_var * 0.9,
                    model  = krig_cfg$model,
                    range  = data_diag / 3,
                    nugget = krig_cfg$nugget)

  if (isTRUE(krig_cfg$fit_variogram)) {
    vgm_model <- tryCatch(
      suppressWarnings(fit.variogram(sample_vgm, model = init_vgm)),
      error = function(e) {
        warning("[Step 4b] Variogram fitting failed; using initial parameters")
        init_vgm
      }
    )
    message("[Step 4b] Variogram (", krig_cfg$model, ") fitted: ",
            "total sill=", round(sum(vgm_model$psill), 3),
            "  range=", round(max(vgm_model$range), 3), "deg",
            "  nugget=", round(vgm_model$psill[1], 3))
  } else {
    vgm_model <- init_vgm
    message("[Step 4b] Variogram (", krig_cfg$model, ") manual parameters: ",
            "sill=", krig_cfg$psill, "  range=", krig_cfg$range,
            "deg  nugget=", krig_cfg$nugget)
  }
}

# ---- 4b.4 Cross-validation (leave-one-out; corresponds to Surfer's 30-point random CV) ----
if (isTRUE(krig_cfg$cross_validate)) {
  message("[Step 4b] Running leave-one-out cross-validation (LOO-CV, ", nrow(pts_sf), " points)...")
  cv_result <- tryCatch(
    krige.cv(value ~ 1, locations = pts_sf, model = vgm_model),
    error = function(e) {
      warning("[Step 4b] Cross-validation failed: ", conditionMessage(e))
      NULL
    }
  )
  if (!is.null(cv_result)) {
    me    <- round(mean(cv_result$residual),                          4)
    rmse  <- round(sqrt(mean(cv_result$residual^2)),                  4)
    mse   <- round(mean(cv_result$residual / sqrt(cv_result$var1.var)), 4)
    rmsse <- round(sqrt(mean((cv_result$residual / sqrt(cv_result$var1.var))^2)), 4)
    message("[Step 4b] Cross-validation results:")
    message("        ME    = ", me,    " (mean error; closer to 0 is better)")
    message("        RMSE  = ", rmse,  " (root mean square error)")
    message("        MSE   = ", mse,   " (standardized mean error; closer to 0 is better)")
    message("        RMSSE = ", rmsse, " (standardized RMSE; closer to 1 is better)")
  }
}

# ---- 4b.5 Build prediction grid and perform kriging interpolation ----
grid_coords <- crds(r_template, na.rm = FALSE)
grid_sf     <- st_as_sf(as.data.frame(grid_coords), coords = c("x", "y"), crs = 4326)

message("[Step 4b] Running kriging interpolation (grid points: ", nrow(grid_sf), "; please wait...)")

krig_result <- krige(
  formula   = value ~ 1,   # Ordinary Kriging, drift term None
  locations = pts_sf,       # Use all data points (no nmax restriction)
  newdata   = grid_sf,
  model     = vgm_model
)

# ---- 4b.6 Write to SpatRaster and clip ----
r_krig_raw         <- r_template
values(r_krig_raw) <- krig_result$var1.pred
names(r_krig_raw)  <- "value"

if (isTRUE(cfg$masking$land_only)) {
  r_kriging <- mask(r_krig_raw, land_vect)
  message("[Step 4b] Clipped to land areas")
} else {
  r_kriging <- r_krig_raw
}

n_valid <- sum(!is.na(values(r_kriging)))
val_min <- round(global(r_kriging, "min", na.rm = TRUE)[[1]], 3)
val_max <- round(global(r_kriging, "max", na.rm = TRUE)[[1]], 3)

message("[Step 4b] Kriging interpolation complete")
message("        Valid cells: ", n_valid, "  Value range: [", val_min, ", ", val_max, "]")
