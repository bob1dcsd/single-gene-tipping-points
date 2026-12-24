library(rEDM)
library(compiler)
source("calculate_dev.R")
library(ggplot2)
library(zoo)

# Read gene expression data
gene_data <- read.csv("data/trunk_cells_all_genes_sorted.csv")

# Extract the target gene column (MPO)
gene_name <- gene_data$MPO

# ========== Build plotting data frame ==========
plot_df <- data.frame(
  Cell_Index = seq_along(gene_name),
  Expression = gene_name
)

# Nature/Science-style theme
nature_theme <- function() {
  theme_classic() +
    theme(
      # Global font
      text = element_text(family = "sans"),
      # Axis titles: bold
      axis.title.x = element_text(size = 35, face = "bold", color = "black"),
      axis.title.y = element_text(size = 35, face = "bold", color = "black"),
      # Axis tick labels: bold
      axis.text.x  = element_text(size = 30, face = "bold", color = "black"),
      axis.text.y  = element_text(size = 30, face = "bold", color = "black"),
      # Axis line width
      axis.line = element_line(linewidth = 2),
      # Axis tick width and length
      axis.ticks = element_line(linewidth = 2),
      axis.ticks.length = unit(0.25, "cm"),
      # Reduce extra margins
      plot.margin = unit(c(0.3, 0.3, 0.3, 0.3), "cm")
    )
}

# ========== Plot ==========
p <- ggplot(plot_df, aes(x = Cell_Index, y = Expression)) +
  geom_point(color = "#4682B4", size = 4, alpha = 1) +
  labs(
    x = "Cell index",
    y = "Expression"
  ) +
  scale_x_continuous(expand = c(0.03, 0)) +
  scale_y_continuous(expand = c(0.02, 0)) +
  nature_theme()

print(p)

