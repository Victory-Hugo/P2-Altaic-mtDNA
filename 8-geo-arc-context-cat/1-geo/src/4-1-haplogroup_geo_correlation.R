library(terra)
library(tidyverse)
library(patchwork)

#* =====Argument parsing=====
args <- commandArgs(trailingOnly = TRUE)

merged_tsv          <- NULL
primary_tsv         <- NULL
elevation_tif       <- NULL
output_figure_dir   <- NULL
output_table_dir    <- NULL
output_report_dir   <- NULL
min_population_size <- 20  #* Minimum population sample size, consistent with Step 3.

i <- 1
while (i <= length(args)) {
  if      (args[i] == "--merged-tsv")          merged_tsv          <- args[i + 1]
  else if (args[i] == "--primary-tsv")         primary_tsv         <- args[i + 1]
  else if (args[i] == "--elevation-tif")       elevation_tif       <- args[i + 1]
  else if (args[i] == "--output-figure-dir")   output_figure_dir   <- args[i + 1]
  else if (args[i] == "--output-table-dir")    output_table_dir    <- args[i + 1]
  else if (args[i] == "--output-report-dir")   output_report_dir   <- args[i + 1]
  else if (args[i] == "--min-population-size") min_population_size <- as.integer(args[i + 1])
  i <- i + 2
}

dir.create(output_figure_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(output_table_dir,  recursive = TRUE, showWarnings = FALSE)
dir.create(output_report_dir, recursive = TRUE, showWarnings = FALSE)

#* =====Read data=====
# Read the merged all-sample table.
dat1 <- readr::read_tsv(merged_tsv, show_col_types = FALSE)
knitr::kable(head(dat1))

# Read the haplogroup primary geographic category table.
dat2 <- readr::read_tsv(primary_tsv, show_col_types = FALSE)
knitr::kable(head(dat2))

#* =====Filter named Altaic populations=====
# Keep only samples from the Altaic dataset with named populations and complete coordinates.
dat3 <- dat1 %>%
  filter(
    source     == "Altaic",  #* Altaic dataset only
    population != "nan",     #* Exclude unnamed populations.
    !is.na(population),
    !is.na(latitude),
    !is.na(longitude)
  )

#* =====Link haplogroups to primary geographic categories=====
# Link each sample haplogroup with its phylogenetic-geographic primary category.
dat4 <- dat3 %>%
  left_join(
    dat2 %>% select(haplogroup, primary_geo_category),  #* Select only the primary category columns.
    by = "haplogroup"
  )

#* =====Geographic category list sorted by descending number of primary-classified haplogroups=====
# Keep only the eight categories used in primary classification (with assigned haplogroups when min_geo_samples_for_primary >= 500).
geo_cats <- c(
  "Western Eurasia",
  "southern East Asia",
  "northern East Asia",
  "Near East",
  "South Asia",
  "Southeast Asia",
  "eastern Siberia",
  "Qinghai-Xizang Plateau"
)

#* =====Compute mean population coordinates=====
dat5 <- dat4 %>%
  group_by(population) %>%
  summarise(
    sample_n       = n(),                           #* population sample size
    mean_latitude  = mean(latitude,  na.rm = TRUE), #* population mean latitude
    mean_longitude = mean(longitude, na.rm = TRUE), #* population mean longitude
    .groups = "drop"
  ) %>%
  filter(sample_n >= min_population_size)           #* Filter small-sample populations.

message(sprintf("[4-1] Number of analyzed populations: %d（n >= %d）", nrow(dat5), min_population_size))

#* =====Extract elevation=====
# Extract elevation in meters at each population mean coordinate from the global DEM.
dem <- terra::rast(elevation_tif)

point_vect <- terra::vect(
  dat5,
  geom = c("mean_longitude", "mean_latitude"),  #* longitude first, then latitude
  crs  = "EPSG:4326"
)

elev_vals <- terra::extract(dem, point_vect) %>%
  as_tibble()

dat5 <- dat5 %>%
  mutate(elevation_m = elev_vals[[2]])  #* elevation (m)

#* =====Compute haplogroup frequencies for each category=====
# For each population, compute the sample frequency of haplogroups in each geographic category.
dat6_list <- lapply(geo_cats, function(cat) {
  dat4 %>%
    group_by(population) %>%
    summarise(
      n_total = n(),
      n_cat   = sum(primary_geo_category == cat, na.rm = TRUE),  #* number of samples in this category
      .groups = "drop"
    ) %>%
    mutate(
      geo_category = cat,
      freq         = n_cat / n_total                              #* haplogroup frequency for this category
    ) %>%
    select(population, geo_category, freq)
})

dat6 <- bind_rows(dat6_list)

# Merge frequencies with population coordinates.
dat7 <- dat5 %>%
  select(population, sample_n, mean_latitude, mean_longitude, elevation_m) %>%
  left_join(dat6, by = "population")

readr::write_tsv(dat7, file.path(output_table_dir, "population_geo_category_freq.tsv"))

#* =====Plot parameters=====
pt_color <- "#2E8B57"    #* Uniform point color (seagreen)
ci_fill  <- "#C1DDDB"    #* confidence interval fill
reg_line <- "#81B3A9"    #* regression line color

# Geographic factor configuration (variable name, display label, x-axis label)
geo_factors <- tibble(
  var    = c("mean_longitude", "mean_latitude", "elevation_m"),   #* variable column names
  letter = c("A", "B", "C"),                                      #* subplot letter group (column identifier)
  xlabel = c("Longitude (°E)", "Latitude (°N)", "Elevation (m)") #* x-axis labels
)

# Geographic category display labels (y-axis titles)
cat_ylabel <- c(
  "Western Eurasia"        = "Western Eurasian haplogroup freq.",
  "southern East Asia"     = "S. East Asian haplogroup freq.",
  "northern East Asia"     = "N. East Asian haplogroup freq.",
  "Near East"              = "Near Eastern haplogroup freq.",
  "South Asia"             = "South Asian haplogroup freq.",
  "Southeast Asia"         = "Southeast Asian haplogroup freq.",
  "eastern Siberia"        = "E. Siberian haplogroup freq.",
  "Qinghai-Xizang Plateau" = "Qinghai-Xizang haplogroup freq."
)

#* =====Generate correlation subplots for each category x factor pair=====
# Row order: geo_cats; column order: longitude, latitude, elevation.
# Name subplot panels as p_{row}_{column} and store them for patchwork assembly.

panel_list  <- list()   #* stores all subplots
stat_rows   <- list()   #* stores statistic rows

row_idx <- 0
for (cat in geo_cats) {
  row_idx <- row_idx + 1

  dat_cat <- dat7 %>% filter(geo_category == cat)

  col_idx <- 0
  for (fi in seq_len(nrow(geo_factors))) {
    col_idx <- col_idx + 1
    fac_var    <- geo_factors$var[fi]
    fac_letter <- geo_factors$letter[fi]
    fac_xlabel <- geo_factors$xlabel[fi]

    # Extract complete data.
    x_vals <- dat_cat[[fac_var]]
    y_vals <- dat_cat$freq
    keep   <- !is.na(x_vals) & !is.na(y_vals)
    x_use  <- x_vals[keep]
    y_use  <- y_vals[keep]
    n_use  <- sum(keep)

    # Pearson correlation
    if (n_use >= 3) {
      ct_p <- cor.test(x_use, y_use, method = "pearson")
      ct_s <- cor.test(x_use, y_use, method = "spearman", exact = FALSE)
      r_val  <- round(ct_p$estimate, 3)
      p_val  <- ct_p$p.value
      rho_val <- round(ct_s$estimate, 3)
      sp_val  <- ct_s$p.value
    } else {
      r_val <- rho_val <- NA_real_
      p_val <- sp_val  <- NA_real_
    }

    # Correlation annotation text.
    if (!is.na(r_val)) {
      p_text   <- if (p_val < 0.001) "p < 0.001" else paste0("p = ", round(p_val, 3))
      cor_label <- paste0("R = ", r_val, ", ", p_text)
    } else {
      cor_label <- "n < 3"
    }

    # Collect statistic rows.
    sig_label <- if (is.na(p_val)) "NA" else if (p_val < 0.001) "***" else if (p_val < 0.01) "**" else if (p_val < 0.05) "*" else "ns"
    stat_rows[[length(stat_rows) + 1]] <- tibble(
      geo_category        = cat,
      geographic_factor   = fac_xlabel,
      n_populations       = n_use,
      pearson_r           = r_val,
      pearson_p           = p_val,
      spearman_rho        = rho_val,
      spearman_p          = sp_val,
      significance        = sig_label
    )

    # Panel title: only the first row shows column titles; only the first column shows category row titles.
    panel_title <- if (row_idx == 1) paste0(fac_letter, ": ", fac_xlabel) else ""
    y_title     <- if (col_idx == 1) cat_ylabel[cat] else ""

    # Draw scatter plot
    dat_panel <- dat_cat %>%
      select(all_of(c("population", fac_var, "freq"))) %>%
      rename(x = all_of(fac_var), y = freq) %>%
      filter(!is.na(x), !is.na(y))

    p_panel <- ggplot(
      dat_panel,
      aes(
        x = x,  #* x-axis: geographic variable
        y = y   #* y-axis: haplogroup frequency
      )
    ) +
      geom_smooth(
        method    = "lm",
        se        = TRUE,
        fill      = ci_fill,   #* confidence interval fill color
        color     = reg_line,  #* regression line color
        linewidth = 0.9
      ) +
      geom_point(
        size  = 2,
        color = pt_color,   #* uniform point color
        alpha = 0.85
      ) +
      annotate(
        "text",
        x     = -Inf,
        y     = Inf,
        label = cor_label,  #* correlation coefficient and p-value annotation
        hjust = -0.06,
        vjust = 1.5,
        color = "#113A34",
        size  = 2.7
      ) +
      labs(
        x     = "",           #* x-axis label is shown in the column-title row; leave panel labels blank to save space.
        y     = y_title,      #* y-axis label shows the category name only in the first column.
        title = panel_title   #* Panel title is shown only in the first row.
      ) +
      theme_bw(base_size = 9) +
      theme(
        panel.grid.major  = element_line(color = scales::alpha("#bdfdf4", 0.5)),
        panel.grid.minor  = element_line(color = scales::alpha("#dffffe", 0.3)),
        plot.title        = element_text(face = "bold", size = 9, hjust = 0.5),
        axis.title.y      = element_text(size = 7.5, color = "#1F1F1F"),
        axis.text         = element_text(color = "#1F1F1F", size = 7),
        plot.margin       = margin(3, 4, 3, 4)
      )

    panel_list[[length(panel_list) + 1]] <- p_panel
  }
}

#* =====Combine all subplots=====
# 8 rows x 3 columns (rows = geographic categories, columns = geographic factors)
p_all <- wrap_plots(panel_list, ncol = 3, nrow = 8)

pdf_file <- file.path(output_figure_dir, "Fig_haplogroup_geo_correlation_all.pdf")
png_file <- file.path(output_figure_dir, "Fig_haplogroup_geo_correlation_all.png")

ggsave(
  filename = pdf_file,
  plot     = p_all,
  width    = 9,    #* Figure width in inches: three columns
  height   = 22,   #* Figure height in inches: eight rows
  units    = "in",
  device   = cairo_pdf
)

ggsave(
  filename = png_file,
  plot     = p_all,
  width    = 9,
  height   = 22,
  units    = "in",
  dpi      = 300   #* output resolution
)

#* =====Write statistics summary table=====
dat_stats <- bind_rows(stat_rows) %>%
  mutate(
    pearson_r   = round(pearson_r,   3),
    pearson_p   = signif(pearson_p,  3),
    spearman_rho = round(spearman_rho, 3),
    spearman_p  = signif(spearman_p,  3)
  )

stats_tsv <- file.path(output_table_dir, "correlation_statistics.tsv")
readr::write_tsv(dat_stats, stats_tsv)

#* =====Write figure and table notes=====
n_pops <- nrow(dat5)

caption_lines <- c(
  "# Figure and table notes for manuscript use",
  "",
  "---",
  "",
  "## Figure caption",
  "",
  paste0(
    "**Supplementary Figure SX. Pearson correlations between geographic factors and ",
    "haplogroup geographic-category frequency across Altaic-speaking populations.** ",
    "Each panel shows the relationship between a geographic variable (column) and the ",
    "proportion of haplogroups assigned to a given geographic category (row) within ",
    "populations of Manchu, Mongolian, and Kazakh ethnic groups (populations with ",
    "≥", min_population_size, " samples, *n* = ", n_pops, " populations). ",
    "Geographic categories follow the primary assignment based on within-category rate ",
    "(within_geo_rate = haplogroup count in category / total samples in category), ",
    "derived from 528,740 modern mtDNA samples spanning 13 geographic regions. ",
    "Columns represent: **(A)** longitude (°E), **(B)** latitude (°N), ",
    "**(C)** elevation (m, extracted from a global 250 m DEM). ",
    "Rows represent the eight geographic categories with sufficient sample coverage: ",
    "Western Eurasia, southern East Asia, northern East Asia, Near East, South Asia, ",
    "Southeast Asia, eastern Siberia, and the Qinghai-Xizang Plateau. ",
    "Solid lines and shaded bands represent ordinary least-squares regression fits with ",
    "95% confidence intervals. Pearson *R* and *p*-values are annotated in each panel. ",
    "Asterisks denote significance levels: *** *p* < 0.001, ** *p* < 0.01, * *p* < 0.05."
  ),
  "",
  "---",
  "",
  "## Table caption",
  "",
  paste0(
    "**Supplementary Table SX. Pearson and Spearman correlations between geographic ",
    "factors and haplogroup geographic-category frequency in Altaic-speaking populations.** ",
    "For each combination of geographic category (row) and geographic factor (column), ",
    "Pearson *R* (with *p*-value) and Spearman ρ (with *p*-value) are reported. ",
    "Analyses were restricted to populations with ≥", min_population_size,
    " individuals (*n* = ", n_pops, " populations). ",
    "Significance codes: *** *p* < 0.001; ** *p* < 0.01; * *p* < 0.05; ns, not significant. ",
    "Columns: geo_category, geographic category of haplogroup origin; ",
    "geographic_factor, geographic variable used in the correlation; ",
    "n_populations, number of populations included; ",
    "pearson_r, Pearson correlation coefficient; pearson_p, two-tailed *p*-value for Pearson *R*; ",
    "spearman_rho, Spearman rank correlation coefficient; spearman_p, two-tailed *p*-value for Spearman ρ; ",
    "significance, significance code."
  )
)

readr::write_lines(caption_lines, file.path(output_report_dir, "figure_table_captions.md"))

#* =====Print summary=====
message(sprintf("[4-1] Done. analyzed populations=%d, correlation tests=%d", n_pops, nrow(dat_stats)))
message(sprintf("[4-1] PDF: %s", pdf_file))
message(sprintf("[4-1] Statistics table: %s", stats_tsv))

p_all
