library(tidyverse)
library(tidyplots)

root_dir <- "/path/to/project/7-molecular-diversity"

#* =====Population grouping visualization=====

# Read within-group summary table
df_within <- read_tsv(file.path(root_dir, "output/Population/1-within/within_group_summary.tsv"))

# Read per-replicate bootstrap table
df_boots <- read_tsv(file.path(root_dir, "output/Population/4-bootstrap/within_group_bootstrap_replicates.tsv"))

# Bar chart of sample size per population
p1 <- df_within |>
  tidyplot(
    x = group,   #* x-axis: population name
    y = n_samples, #* y-axis: sample count
    color = group  #* color by population
  ) |>
  add_mean_bar() |>
  add_data_labels(
    label = n_samples,      #* annotate sample size values
    label_position = "above" #* place label above bar top
  ) |>
  adjust_x_axis(rotate_labels = 90) |>
  sort_x_axis_labels(.reverse = TRUE) |>
  remove_legend() |>
  adjust_title("Number of samples")

# Bootstrap pi violin + beeswarm plot
p2 <- df_boots |>
  filter(metric == "pi") |>
  tidyplot(
    x = group, #* x-axis: population name
    y = value, #* y-axis: bootstrap sampled value
    color = group
  ) |>
  add_data_points_beeswarm(
    size = 0.5,          #* point size
    alpha = 0.05,        #* transparency to reduce overplotting
    rasterize = TRUE,    #* rasterize for faster rendering
    rasterize_dpi = 600  #* rasterization resolution
  ) |>
  add_violin() |>
  adjust_x_axis(rotate_labels = 90) |>
  remove_legend() |>
  sort_x_axis_labels(.reverse = TRUE) |>
  adjust_title("Bootstrap of nucleotide diversity (pi)")

# Bootstrap theta_w violin + beeswarm plot
p3 <- df_boots |>
  filter(metric == "theta_w") |>
  tidyplot(
    x = group,
    y = value,
    color = group
  ) |>
  add_data_points_beeswarm(size = 0.5, alpha = 0.05, rasterize = TRUE, rasterize_dpi = 600) |>
  add_violin() |>
  adjust_x_axis(rotate_labels = 90) |>
  remove_legend() |>
  sort_x_axis_labels(.reverse = TRUE) |>
  adjust_title("Bootstrap of Watterson's theta (theta_w)")

# Bootstrap theta_s violin + beeswarm plot (theta_S = S/L, no harmonic sample-size correction)
p4 <- df_boots |>
  filter(metric == "theta_s") |>
  tidyplot(
    x = group,
    y = value,
    color = group
  ) |>
  add_data_points_beeswarm(size = 0.5, alpha = 0.05, rasterize = TRUE, rasterize_dpi = 600) |>
  add_violin() |>
  adjust_x_axis(rotate_labels = 90) |>
  remove_legend() |>
  sort_x_axis_labels(.reverse = TRUE) |>
  adjust_title("Bootstrap of theta_S (S/L)")

# Bootstrap Tajima's D violin + beeswarm plot
p5 <- df_boots |>
  filter(metric == "tajima_d") |>
  tidyplot(
    x = group,
    y = value,
    color = group
  ) |>
  add_data_points_beeswarm(size = 0.5, alpha = 0.05, rasterize = TRUE, rasterize_dpi = 600) |>
  add_violin() |>
  adjust_x_axis(rotate_labels = 90) |>
  remove_legend() |>
  sort_x_axis_labels(.reverse = TRUE) |>
  adjust_title("Bootstrap of Tajima's D")

# Bootstrap haplotype diversity violin + beeswarm plot
p6 <- df_boots |>
  filter(metric == "haplotype_diversity") |>
  tidyplot(
    x = group,
    y = value,
    color = group
  ) |>
  add_data_points_beeswarm(size = 0.5, alpha = 0.05, rasterize = TRUE, rasterize_dpi = 600) |>
  add_violin() |>
  adjust_x_axis(rotate_labels = 90) |>
  remove_legend() |>
  sort_x_axis_labels(.reverse = TRUE) |>
  adjust_title("Bootstrap of haplotype diversity")

# Combine six plots and save as PDF
dir.create(file.path(root_dir, "output/Population/figures"), recursive = TRUE, showWarnings = FALSE)

p_all <- patchwork::wrap_plots(p1, p2, p3, p4, p5, p6) +
  patchwork::plot_layout(ncol = 2) +        #* two-column layout, six plots in three rows
  patchwork::plot_annotation(tag_levels = "A")

ggsave(
  filename = file.path(root_dir, "output/Population/figures/merge.pdf"),
  plot     = p_all,
  width    = 20,  #* unit: cm
  height   = 48,  #* six plots in three rows, increased height
  units    = "cm"
)

#* =====Population_Province grouping visualization=====

# Read within-group summary table
df_within_pp <- read_tsv(file.path(root_dir, "output/Population_Province/1-within/within_group_summary.tsv"))

# Read per-replicate bootstrap table
df_boots_pp <- read_tsv(file.path(root_dir, "output/Population_Province/4-bootstrap/within_group_bootstrap_replicates.tsv"))

# Bar chart of sample size per population
p1_pp <- df_within_pp |>
  tidyplot(
    x = group,
    y = n_samples,
    color = group
  ) |>
  add_mean_bar() |>
  add_data_labels(
    label = n_samples,
    label_position = "above",
    fontsize = 5            #* reduce font size for 34-group labels
  ) |>
  adjust_x_axis(rotate_labels = 90) |>
  sort_x_axis_labels(.reverse = TRUE) |>
  remove_legend() |>
  adjust_title("Number of samples")

# Bootstrap pi violin + beeswarm plot
p2_pp <- df_boots_pp |>
  filter(metric == "pi") |>
  tidyplot(
    x = group,
    y = value,
    color = group
  ) |>
  add_data_points_beeswarm(
    size = 0.3,          #* smaller points for 34-group limited space
    alpha = 0.03,        #* lower transparency
    rasterize = TRUE,
    rasterize_dpi = 600
  ) |>
  add_violin() |>
  adjust_x_axis(rotate_labels = 90) |>
  remove_legend() |>
  sort_x_axis_labels(.reverse = TRUE) |>
  adjust_title("Bootstrap of nucleotide diversity (pi)")

# Bootstrap theta_w violin + beeswarm plot
p3_pp <- df_boots_pp |>
  filter(metric == "theta_w") |>
  tidyplot(
    x = group,
    y = value,
    color = group
  ) |>
  add_data_points_beeswarm(size = 0.3, alpha = 0.03, rasterize = TRUE, rasterize_dpi = 600) |>
  add_violin() |>
  adjust_x_axis(rotate_labels = 90) |>
  remove_legend() |>
  sort_x_axis_labels(.reverse = TRUE) |>
  adjust_title("Bootstrap of Watterson's theta (theta_w)")

# Bootstrap theta_s violin + beeswarm plot (theta_S = S/L, no harmonic sample-size correction)
p4_pp <- df_boots_pp |>
  filter(metric == "theta_s") |>
  tidyplot(
    x = group,
    y = value,
    color = group
  ) |>
  add_data_points_beeswarm(size = 0.3, alpha = 0.03, rasterize = TRUE, rasterize_dpi = 600) |>
  add_violin() |>
  adjust_x_axis(rotate_labels = 90) |>
  remove_legend() |>
  sort_x_axis_labels(.reverse = TRUE) |>
  adjust_title("Bootstrap of theta_S (S/L)")

# Bootstrap Tajima's D violin + beeswarm plot
p5_pp <- df_boots_pp |>
  filter(metric == "tajima_d") |>
  tidyplot(
    x = group,
    y = value,
    color = group
  ) |>
  add_data_points_beeswarm(size = 0.3, alpha = 0.03, rasterize = TRUE, rasterize_dpi = 600) |>
  add_violin() |>
  adjust_x_axis(rotate_labels = 90) |>
  remove_legend() |>
  sort_x_axis_labels(.reverse = TRUE) |>
  adjust_title("Bootstrap of Tajima's D")

# Bootstrap haplotype diversity violin + beeswarm plot
p6_pp <- df_boots_pp |>
  filter(metric == "haplotype_diversity") |>
  tidyplot(
    x = group,
    y = value,
    color = group
  ) |>
  add_data_points_beeswarm(size = 0.3, alpha = 0.03, rasterize = TRUE, rasterize_dpi = 600) |>
  add_violin() |>
  adjust_x_axis(rotate_labels = 90) |>
  remove_legend() |>
  sort_x_axis_labels(.reverse = TRUE) |>
  adjust_title("Bootstrap of haplotype diversity")

# Combine six plots and save as PDF (34 populations require a larger canvas)
dir.create(file.path(root_dir, "output/Population_Province/figures"), recursive = TRUE, showWarnings = FALSE)

p_all_pp <- patchwork::wrap_plots(p1_pp, p2_pp, p3_pp, p4_pp, p5_pp, p6_pp) +
  patchwork::plot_layout(ncol = 2) +        #* two-column layout, six plots in three rows
  patchwork::plot_annotation(tag_levels = "A")

ggsave(
  filename = file.path(root_dir, "output/Population_Province/figures/merge.pdf"),
  plot     = p_all_pp,
  width    = 60,   #* wider canvas needed for 34 populations
  height   = 120,  #* six plots in three rows, increased height
  units    = "cm"
)
