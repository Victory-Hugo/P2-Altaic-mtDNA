#! /usr/bin/env Rscript
# -*- coding: UTF-8 -*-

library(ggplot2)
library(dplyr)
library(tidyr)
library(readr)
library(patchwork)

#* =====Argument parsing=====
args <- commandArgs(trailingOnly = TRUE)
# args: [1]=long-format data TSV, [2]=color TSV, [3]=output PDF
input_bar   <- args[1]  #* long-format barplot data（barplot_long.tsv）
input_color <- args[2]  #* geographic category colors（color_clean.tsv）
output_pdf  <- args[3]  #* Output PDF path

#* =====Read colors=====

# Read the tab-delimited color table with a header row.
dat_color <- read_tsv(
  input_color,
  show_col_types = FALSE
)
color_vec <- setNames(dat_color$color, dat_color$geo_category) #* named color vector
all_geos  <- names(color_vec) #* geographic category order, matching the color table

#* =====Read barplot data=====

dat1 <- read_tsv(input_bar, show_col_types = FALSE)

# Fix geo_category factor levels to match the color-table order.
dat1$geo_category <- factor(dat1$geo_category, levels = all_geos)

#* =====Group by Population_Province=====

dat_pp <- dat1 |> filter(group_type == "Population_Province")

# Sort populations by descending northern East Asia proportion.
pp_order <- dat_pp |>
  filter(geo_category == "northern East Asia") |>
  arrange(desc(proportion)) |>
  pull(group_value)
dat_pp$group_value <- factor(dat_pp$group_value, levels = pp_order)

p1 <- ggplot(dat_pp, aes(
  x    = group_value,  #* x-axis: Population x Province group
  y    = proportion,   #* y-axis: geographic-source proportion
  fill = geo_category  #* fill color: geographic-source category
)) +
  geom_bar(
    stat     = "identity",  #* The proportion column is already proportional; stack directly.
    position = position_stack(reverse = FALSE), #* The first factor level is at the bottom.
    width    = 0.8                              #* bar width
  ) +
  scale_fill_manual(
    values = color_vec, #* Use colors from the color table.
    breaks = all_geos,  #* Legend order matches the color table.
    drop   = FALSE      #* Keep absent categories so the legend remains complete.
  ) +
  scale_y_continuous(
    labels = scales::percent,
    expand = expansion(mult = c(0, 0.02))
    # Do not set limits: use coord_cartesian to clip the display range and avoid dropping data due to floating-point error.
  ) +
  coord_cartesian(ylim = c(0, 1.005), clip = "on") +
  labs(
    title = "Haplogroup Geographic Source Proportion by Population × Province",
    x     = NULL,
    y     = "Proportion",
    fill  = "Geographic Source"
  ) +
  theme_classic(base_size = 9) +
  theme(
    axis.text.x     = element_text(angle = 90, hjust = 1, vjust = 0.5, size = 6.5), #* Vertical x-axis labels
    legend.position = "right",
    legend.key.size = unit(0.35, "cm"),
    legend.text     = element_text(size = 7.5),
    plot.title      = element_text(size = 9, face = "bold")
  )

#* =====Group by Province=====

dat_prov <- dat1 |> filter(group_type == "Province")

# Sort by descending northern East Asia proportion.
prov_order <- dat_prov |>
  filter(geo_category == "northern East Asia") |>
  arrange(desc(proportion)) |>
  pull(group_value)
dat_prov$group_value <- factor(dat_prov$group_value, levels = prov_order)

p2 <- ggplot(dat_prov, aes(
  x    = group_value,
  y    = proportion,
  fill = geo_category
)) +
  geom_bar(
    stat     = "identity",
    position = position_stack(reverse = FALSE),
    width    = 0.8
  ) +
  scale_fill_manual(
    values = color_vec,
    breaks = all_geos,
    drop   = FALSE
  ) +
  scale_y_continuous(
    labels = scales::percent,
    expand = expansion(mult = c(0, 0.02))
  ) +
  coord_cartesian(ylim = c(0, 1.005), clip = "on") +
  labs(
    title = "by Province",
    x     = NULL,
    y     = "Proportion",
    fill  = "Geographic Source"
  ) +
  theme_classic(base_size = 9) +
  theme(
    axis.text.x     = element_text(angle = 90, hjust = 1, vjust = 0.5, size = 7.5),
    legend.position = "right",
    legend.key.size = unit(0.35, "cm"),
    legend.text     = element_text(size = 7.5),
    plot.title      = element_text(size = 9, face = "bold")
  )

#* =====Group by Population=====

dat_pop <- dat1 |> filter(group_type == "Population")

# Sort by descending northern East Asia proportion.
pop_order <- dat_pop |>
  filter(geo_category == "northern East Asia") |>
  arrange(desc(proportion)) |>
  pull(group_value)
dat_pop$group_value <- factor(dat_pop$group_value, levels = pop_order)

p3 <- ggplot(dat_pop, aes(
  x    = group_value,
  y    = proportion,
  fill = geo_category
)) +
  geom_bar(
    stat     = "identity",
    position = position_stack(reverse = FALSE),
    width    = 0.6  #* Population has only three bars, so use slightly narrower bars.
  ) +
  scale_fill_manual(
    values = color_vec,
    breaks = all_geos,
    drop   = FALSE
  ) +
  scale_y_continuous(
    labels = scales::percent,
    expand = expansion(mult = c(0, 0.02))
  ) +
  coord_cartesian(ylim = c(0, 1.005), clip = "on") +
  labs(
    title = "by Population",
    x     = NULL,
    y     = "Proportion",
    fill  = "Geographic Source"
  ) +
  theme_classic(base_size = 9) +
  theme(
    axis.text.x     = element_text(angle = 0, hjust = 0.5, size = 8),  #* Horizontal Population labels
    legend.position = "right",
    legend.key.size = unit(0.35, "cm"),
    legend.text     = element_text(size = 7.5),
    plot.title      = element_text(size = 9, face = "bold")
  )

#* =====Combine panels and write PDF=====

# Layout: Population_Province on top as a wide panel; Province and Population side by side below.
combined <- p1 / (p2 | p3) +
  plot_layout(
    guides  = "collect", #* Shared legend
    heights = c(2, 1)    #* Population_Province is twice the height of the lower row.
  ) &
  theme(legend.position = "right")

ggsave(
  output_pdf,
  combined,
  width  = 20,  #* width 20 cm
  height = 22,  #* height 22 cm
  units  = "cm",
  dpi    = 300
)

message("Barplot PDF saved: ", output_pdf)
