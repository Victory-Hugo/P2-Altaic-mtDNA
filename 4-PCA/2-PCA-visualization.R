# ============================================================================
# PCA result scatter plot
# Uses base R graphics functions following the classic PCA visualization style
# ============================================================================

# Load required packages
library(tidyverse)
library(RColorBrewer)
# ============================================================================
# 1. Data loading and preprocessing
# ============================================================================
PCA_result_file <- "/path/to/pca/data/output/PCA_for_visualization.csv" #! Must have columns: ID, PC1, PC2, Class_big, Class_small
color_file <- "/path/to/pca/data/conf/color_language_family.csv" #! Must have columns: color, Class_big
OUT_pdf_file <- "/path/to/pca/data/output/PCA_R_plot_UMAP.pdf"


# Read PCA result data
cat("Reading PCA data...\n")
# ! Note: modify the paths above to match your actual data location
data <- read.csv(PCA_result_file, header = TRUE)

# Basic data overview
cat("Data overview:\n")
cat("Number of samples:", nrow(data), "\n")
cat("Number of variables:", ncol(data), "\n")
print(str(data))

# Extract classification information
Class_big_levels <- unique(data$Class_big) #todo Note: verify column names Class_big and Class_small in the CSV file
class_small_levels <- unique(data$Class_small) #todo Note: verify column names Class_big and Class_small in the CSV file

cat("\nClass_big categories (", length(Class_big_levels), "):", paste(Class_big_levels, collapse=", "), "\n")
cat("Class_small categories (", length(class_small_levels), "):", paste(class_small_levels, collapse=", "), "\n")

# ============================================================================
# 2. Data preparation
# ============================================================================

# Extract principal component data
PC1 <- data$PC1
PC2 <- data$PC2
#PC3 <- data$PC3

# Build complete data frame
frame <- data.frame(
  ID = data$ID,
  PC1 = PC1,
  PC2 = PC2,
  #PC3 = PC3, #! Comment out this line if PC3 data is not available
  Class_big = data$Class_big,
  Class_small = data$Class_small
)

cat("\nData frame created with", nrow(frame), "samples\n")

# ============================================================================
# 3. Color and shape mapping setup
# ============================================================================


# ========== Read color mapping from color.csv ===========
color_map_file <- color_file
color_df <- read.csv(color_map_file, header = TRUE, stringsAsFactors = FALSE)
color_map_from_file <- setNames(color_df$color, color_df$Class_big)
# Automatic fallback color palette
auto_palette <- brewer.pal(max(8, length(Class_big_levels)), "Set2")
if (length(Class_big_levels) > length(auto_palette)) {
    auto_palette <- colorRampPalette(brewer.pal(8, "Set2"))(length(Class_big_levels))
}
auto_palette_idx <- 1

color_mapping <- c()
for (big_class in Class_big_levels) {
  if (!is.na(color_map_from_file[big_class])) {
    color_mapping[big_class] <- color_map_from_file[big_class]
  } else {
    # Assign color automatically
    color_mapping[big_class] <- auto_palette[auto_palette_idx]
    auto_palette_idx <- auto_palette_idx + 1
    cat(sprintf("No color assigned for category %s, please check.\n", big_class))
  }
}

# Define shape values (point shapes supported by base R graphics)
shape_palette <- c(0, 1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12, 13, 14, 15,
                  16, 17, 18, 19, 20, 21, 22, 23, 24, 25)

# Assign shapes to Class_small within each Class_big
create_shape_mapping <- function(data, big_levels, shape_values) {
  shape_map <- c()

  for (big_class in big_levels) {
    small_classes <- unique(data$Class_small[data$Class_big == big_class])
    small_classes <- sort(small_classes)  # Sort to ensure consistency

    # Restart shape assignment from the first shape within each big category
    shape_idx <- 1

    for (small_class in small_classes) {
      shape_map[small_class] <- shape_values[shape_idx]
      shape_idx <- shape_idx + 1
      if (shape_idx > length(shape_values)) shape_idx <- 1
    }
  }
  return(shape_map)
}

shape_mapping <- create_shape_mapping(data, Class_big_levels, shape_palette)

# Print mapping information
cat("\n=== Color mapping ===\n")
for (i in seq_along(color_mapping)) {
  cat(sprintf("%-12s: %s\n", names(color_mapping)[i], color_mapping[i]))
}

cat("\n=== Shape mapping ===\n")
for (i in seq_along(shape_mapping)) {
  cat(sprintf("%-20s: %2d\n", names(shape_mapping)[i], shape_mapping[i]))
}

# ============================================================================
# 4. Plot parameter settings
# ============================================================================


# Define plot parameters
plot_params <- list(
  # Figure dimensions
  pdf_width = 35,  #* PDF width
  pdf_height = 35, #* PDF height

  # Axis parameters
  axis_text_size = 2,      # Axis tick label size
  axis_label_size = 3,     # Axis title size
  title_size = 3,          # Plot title size

  # Point parameters
  point_size = 3,          # Point size
  point_alpha = 0.8,       # Point transparency (applied via color)
  point_lwd = 3,           # Point border line width

  # Legend parameters
  legend_text_size = 2,    # Legend text size
  legend_point_size = 2,   # Point size in legend
  legend_ncol = 5          # Number of legend columns
)

cat("\n=== Plot parameters ===\n")
cat("Point size:", plot_params$point_size, "\n")
cat("Axis tick label size:", plot_params$axis_text_size, "\n")
cat("Axis title size:", plot_params$axis_label_size, "\n")

# ============================================================================
# 5. Main plot drawing
# ============================================================================

cat("\nStarting PCA scatter plot...\n")

# Create PDF output file
#! Note: update the paths at the top of this script to match your actual data location
pdf(OUT_pdf_file, width = plot_params$pdf_width, height = plot_params$pdf_height)

# Set layout: main plot on top, legend below
layout(matrix(c(1, 2)), widths = c(1, 1), heights = c(4, 1))

# === Draw main scatter plot ===
par(mar = c(5, 5, 4, 2))  # Increase margins to accommodate larger text

# Create blank plot frame
plot(PC1, PC2,
     type = "n",                           # Do not draw points; only create the frame
     xlab = "PC1",                         # X-axis label
     ylab = "PC2",                         # Y-axis label
     main = "PCA",                         # Plot title
     cex.axis = plot_params$axis_text_size,    # Axis tick label size
     cex.lab = plot_params$axis_label_size,    # Axis title size
     cex.main = plot_params$title_size,        # Title size
     mgp = c(3, 1, 0))                     # Axis position adjustment



# Draw points by category

# Draw scatter points by category, with border line width support
draw_points_by_class <- function(frame, big_levels, color_map, shape_map, point_size, point_lwd = 1) {
  points_drawn <- 0

  for (big_class in big_levels) {
    small_classes <- unique(frame$Class_small[frame$Class_big == big_class])
    small_classes <- sort(small_classes)

    cat("Drawing", big_class, "category with", length(small_classes), "sub-categories\n")

    for (small_class in small_classes) {
      # Subset data for the current category
      current_data <- subset(frame, Class_big == big_class & Class_small == small_class)

      if (nrow(current_data) > 0) {
        # Draw points
        points(current_data$PC1, current_data$PC2,
               pch = shape_map[small_class],      # Point shape
               bg = color_map[big_class],         # Fill color
               col = color_map[big_class],        # Border color
               cex = point_size,                  # Point size
               lwd = point_lwd)                   # Border line width

        points_drawn <- points_drawn + nrow(current_data)
        cat("  -", small_class, ":", nrow(current_data), "points\n")
      }
    }
  }

  cat("Total points drawn:", points_drawn, "\n")
}

# Draw points with border line width parameter
draw_points_by_class(frame, Class_big_levels, color_mapping, shape_mapping, plot_params$point_size, plot_params$point_lwd)

# ============================================================================
# 6. Legend drawing
# ============================================================================

# === Draw legend ===
par(mar = c(1, 1, 1, 1))  # Reduce margins for the legend area
plot.new()

# Build legend data
create_legend_data <- function(data, big_levels, color_map, shape_map) {
  legend_items <- list(
    labels = c(),
    colors = c(),
    shapes = c(),
    fonts = c()
  )

  for (big_class in big_levels) {
    # Add big-category header
    legend_items$labels <- c(legend_items$labels, big_class)
    legend_items$colors <- c(legend_items$colors, NA)
    legend_items$shapes <- c(legend_items$shapes, NA)
    legend_items$fonts <- c(legend_items$fonts, 2)  # Bold

    # Add small categories
    small_classes <- unique(data$Class_small[data$Class_big == big_class])
    small_classes <- sort(small_classes)

    for (small_class in small_classes) {
      legend_items$labels <- c(legend_items$labels, paste("  ", small_class))
      legend_items$colors <- c(legend_items$colors, color_map[big_class])
      legend_items$shapes <- c(legend_items$shapes, shape_map[small_class])
      legend_items$fonts <- c(legend_items$fonts, 1)  # Normal font
    }
  }

  return(legend_items)
}

legend_data <- create_legend_data(data, Class_big_levels, color_mapping, shape_mapping)

# Draw legend
legend("center",
       legend = legend_data$labels,
       pch = legend_data$shapes,
       pt.bg = legend_data$colors,
       col = legend_data$colors,
       ncol = plot_params$legend_ncol,
       cex = plot_params$legend_text_size,
       pt.cex = plot_params$legend_point_size,
       bty = "n",                          # No border
       text.font = legend_data$fonts,
       xpd = TRUE)

# Close PDF device
dev.off()

cat("\nPDF figure saved to:", OUT_pdf_file, "\n")

# ============================================================================
# 7. Data summary and export
# ============================================================================

# # Build detailed classification summary table
# create_classification_summary <- function(data, color_map, shape_map) {
#   summary_table <- data %>%
#     select(ID, Class_big, Class_small, PC1, PC2, PC3) %>%
#     arrange(Class_big, Class_small, ID) %>%
#     mutate(
#       Color = color_map[Class_big],
#       Shape = shape_map[Class_small],
#       Color_Name = names(color_map)[match(Class_big, names(color_map))]
#     )
#
#   return(summary_table)
# }

# classification_summary <- create_classification_summary(data, color_mapping, shape_mapping)

# # Print summary information
# cat("\n=== Classification summary ===\n")
# summary_stats <- classification_summary %>%
#   group_by(Class_big, Class_small) %>%
#   summarise(
#     Count = n(),
#     Color = first(Color),
#     Shape = first(Shape),
#     .groups = "drop"
#   ) %>%
#   arrange(Class_big, Class_small)

# print(summary_stats)


















