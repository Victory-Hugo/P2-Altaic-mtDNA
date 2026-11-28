library(tidyverse)
library(patchwork)
library(ggpubr)
library(ggExtra)
#! Before running, prepare input files following the instructions in `6-lat-lon-frequency-linear-correlation/markdown/0-usage-notes.md`
# Set working directory
setwd('/path/to/project/5-Geographic/6-lat-lon-frequency-linear-correlation')
# Load data
data <- read.csv('./conf/1.csv', header = TRUE, row.names = 1)
data
# Check for NULL or NA values in the data
if (any(is.null(data)) || any(is.na(data))) {
  stop("Data contains NULL or NA values. Please check the input file.")
}

# 获取所有unique的index值
unique_indices <- unique(data$index)

#TODO Customize shapes and colors
scatter_shapes <- c(17)  # Set point shape to triangle
scatter_size <- 2.5  # Set point size
line_width <- 1.5  # Set line width
custom_colors <- c("#81B3A9")  # Set point color
ci_color <- "#C1DDDB"  # Confidence interval fill color

# Define a function to create a single scatter plot with correlation annotation
create_plot <- function(group_data, x_var, y_var, x_label, y_label, index_name) {
  # Calculate Pearson correlation coefficient and p-value
  cor_test <- cor.test(group_data[[x_var]], group_data[[y_var]], method = "pearson")
  r_value <- round(cor_test$estimate, 3)
  p_value <- cor_test$p.value

  # Format p-value
  if (p_value < 0.001) {
    p_text <- "p < 0.001"
  } else {
    p_text <- paste("p =", round(p_value, 3))
  }

  # Compose annotation label
  cor_label <- paste("R =", r_value, "", p_text)

  # Create base scatter plot
  p <- ggplot(group_data, aes(x = .data[[x_var]], y = .data[[y_var]])) +
    geom_point(size = scatter_size, color = custom_colors, shape = scatter_shapes) +
    geom_smooth(method = "lm", se = TRUE, fill = ci_color, color = ci_color, size = line_width) +
    theme_bw() +
    theme(
        panel.grid.major = element_line(color = alpha("#bdfdf4", 0.5)),
        panel.grid.minor = element_line(color = alpha("#dffffe", 0.3)),
        aspect.ratio = 1
        ) +
    annotate("text",
             x = -Inf, y = Inf,
             label = cor_label,
             hjust = -0.1, vjust = 1.1,
             color = '#113A34',
             size = 3.5) +
    xlab(paste(x_label, index_name, sep = ": ")) + ylab(y_label)

  # Add marginal density plots
  p_with_marginals <- ggMarginal(
    p,
    type = "density",
    margins = "both",
    size = 10,
    fill = "#81B3A9",
    color = "#81B3A9",
    alpha = 0.7
  )

  return(p_with_marginals)
}

# Generate plots for each unique index value
all_plots <- list()

for (index_value in unique_indices) {
  # Subset data for the current index
  group_data <- subset(data, index == index_value)

  # Create latitude plot
  plot_lat <- create_plot(group_data, "Fre", "Lat", "Frequency", "Latitude", index_value)

  # Create longitude plot
  plot_long <- create_plot(group_data, "Fre", "Long", "Frequency", "Longitude", index_value)

  # Append both plots to the list
  all_plots <- append(all_plots, list(plot_lat, plot_long))
}

# Combine all plots using patchwork: 2 plots per row (latitude and longitude)
combined_plot <- wrap_plots(all_plots, ncol = 2) +
  plot_annotation(tag_levels = 'A') &  # Add panel labels A, B, C, D...
  theme(plot.tag = element_text(size = 12, face = "bold"))  # Set label style

# Save the combined figure
ggsave(
  "./output/combined_plots.pdf",
  plot = combined_plot,
  width = 12,
  height = 6 * length(unique_indices),  # Adjust height based on number of indices
  units = "in"
)
