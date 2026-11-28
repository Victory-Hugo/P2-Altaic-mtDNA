library(tidyplots)
library(tidyverse)
library(ggrepel)

# Parse CLI arguments
args       <- commandArgs(trailingOnly = TRUE)
input_tsv  <- args[1] #* Full comparison results TSV path
color_tsv  <- args[2] #* Color scheme TSV path
output_dir <- args[3] #* Figure output directory

dir.create(output_dir, showWarnings = FALSE, recursive = TRUE)

#* =====Read data=====

dat1 <- read_tsv(input_tsv, show_col_types = FALSE)
dat2 <- read_tsv(color_tsv,
  col_names      = c("macro_raw", "color"),
  show_col_types = FALSE)

knitr::kable(head(dat1))
knitr::kable(head(dat2))

#* =====Build macro-haplogroup prefix mapping=====

dat2 <- dat2 |>
  mutate(macro = str_remove(macro_raw, "\\*$"))

macro_order_vec <- dat2$macro

all_haps <- dat1 |> distinct(Haplogroup) |> pull(Haplogroup)

# Prefix matching: haplogroup starts with macro; take longest prefix
hap_macro_map <- tibble(Haplogroup = all_haps) |>
  crossing(dat2 |> select(macro, color)) |>
  filter(str_starts(Haplogroup, fixed(macro))) |>
  slice_max(nchar(macro), by = Haplogroup, n = 1) |>
  select(Haplogroup, macro, color)

# Unmatched haplogroups: recursively find nearest phylogenetic color
# Strategy: first check if any macro uses this haplogroup name as a prefix (hap is ancestor),
# then shorten hap
unmatched_haps <- setdiff(all_haps, hap_macro_map$Haplogroup)

if (length(unmatched_haps) > 0) {
  macros_vec <- dat2$macro
  colors_vec <- dat2$color

  # Phylogenetic relationships not covered by string prefix (K->U, V->HV)
  phylo_fallback <- c(K = "U", V = "HV")

  find_closest_color <- function(hap) {
    if (nchar(hap) == 0) return(list(macro = "other", color = "#AAAAAA"))
    desc_idx <- which(str_starts(macros_vec, fixed(hap)))
    if (length(desc_idx) > 0) {
      best <- desc_idx[which.min(nchar(macros_vec[desc_idx]))]
      return(list(macro = macros_vec[best], color = colors_vec[best]))
    }
    # Check phylogenetic fallback (single-letter prefix match)
    prefix1 <- substr(hap, 1, 1)
    if (prefix1 %in% names(phylo_fallback)) {
      target <- phylo_fallback[[prefix1]]
      idx    <- which(macros_vec == target)
      if (length(idx) > 0) return(list(macro = target, color = colors_vec[idx[1]]))
    }
    find_closest_color(substr(hap, 1, nchar(hap) - 1))
  }

  unmatched_rows <- map_dfr(unmatched_haps, function(h) {
    res <- find_closest_color(h)
    tibble(Haplogroup = h, macro = res$macro, color = res$color)
  })

  hap_macro_map <- bind_rows(hap_macro_map, unmatched_rows)

  still_gray <- sum(unmatched_rows$macro == "other")
  message("Unmatched haplogroups: ", length(unmatched_haps),
          ", still gray after phylogenetic color fallback: ", still_gray)
}

# Macro-haplogroup -> named color vector
color_vec <- hap_macro_map |>
  distinct(macro, color) |>
  with(setNames(color, macro))

#* =====Four-group comparison parameters=====

TOP_N <- 20  #* Number of haplogroups to highlight per group

comparisons <- list(
  list(g1 = "北方满族", g2 = "南方满族",  title = "Northern Manchu vs Southern Manchu", outfile = "manhattan_northern_vs_southern_manchu.pdf"),
  list(g1 = "满族",     g2 = "蒙古族",    title = "Manchu vs Mongolian",                outfile = "manhattan_manchu_vs_mongolian.pdf"),
  list(g1 = "满族",     g2 = "哈萨克族",  title = "Manchu vs Kazakh",                   outfile = "manhattan_manchu_vs_kazakh.pdf"),
  list(g1 = "蒙古族",   g2 = "哈萨克族",  title = "Mongolian vs Kazakh",                outfile = "manhattan_mongolian_vs_kazakh.pdf")
)

#* =====Plot and save per group=====

for (comp in comparisons) {

  dat_plot <- dat1 |>
    filter(Group1 == comp$g1, Group2 == comp$g2) |>
    mutate(freq_diff = Frequency_Group1 - Frequency_Group2) |>
    left_join(hap_macro_map, by = "Haplogroup") |>
    mutate(
      macro_rank = match(macro, macro_order_vec),
      macro_rank = replace_na(as.numeric(macro_rank), Inf)
    ) |>
    arrange(macro_rank, Haplogroup) |>
    mutate(x_pos = row_number())

  # Automatic threshold: take the TOP_N-th largest absolute frequency difference, symmetric positive/negative
  sorted_abs <- sort(abs(dat_plot$freq_diff), decreasing = TRUE)
  threshold  <- if (length(sorted_abs) >= TOP_N) sorted_abs[TOP_N] else min(sorted_abs)

  y_min <- min(min(dat_plot$freq_diff) * 1.15, -threshold * 1.5)
  y_max <- max(max(dat_plot$freq_diff) * 1.15,  threshold * 1.5)

  cur_color_vec <- color_vec[names(color_vec) %in% dat_plot$macro]

  p <- dat_plot |>
    tidyplot(x = x_pos, y = freq_diff, color = macro) |>
    add_data_points(size = 1.2, alpha = 0.85) |>
    add_reference_lines(
      y         = c(threshold, -threshold), #* Symmetric positive/negative threshold lines
      linetype  = "dashed",
      linewidth = 0.4
    ) |>
    add_data_labels_repel(
      label        = Haplogroup,
      data         = filter_rows(abs(freq_diff) >= threshold), #* Only highlight top haplogroups
      fontsize     = 6,
      segment.size = 0.25,
      box.padding  = 0.3,
      max.overlaps = Inf
    ) |>
    adjust_x_axis(title = "Haplogroup", labels = NULL, breaks = NULL) |>
    adjust_y_axis(title = "Frequency Difference", limits = c(y_min, y_max)) |>
    adjust_colors(new_colors = cur_color_vec) |>
    remove_legend() |>
    add_title(comp$title)

  save_plot(
    plot     = p,
    filename = file.path(output_dir, comp$outfile),
    width    = 160,
    height   = 160,
    units    = "mm"
  )
  message("Saved: ", comp$outfile, "  threshold=", round(threshold, 4))
}
