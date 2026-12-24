library(rEDM)
library(compiler)
source("calculate_dev.R")
library(ggplot2)
library(zoo)
source("hampel_filter.R")

# ========== 1. Read gene expression data ==========
gene_data <- read.csv("data/trunk_cells_all_genes_sorted.csv")

# ========== 2. Select gene and extract expression ==========
# Change gene_name to analyze a different gene (e.g., "TAL1")
gene_name <- "MPO"
gene_expr <- gene_data[[gene_name]]   # Extract the column dynamically by name

# ========== 3. Preprocess gene_expr ==========
gene_expr <- gene_expr[800:1200]              # Slice the target cell range
gene_expr <- gene_expr[gene_expr != 0 & !is.na(gene_expr)]  # Remove zeros and NAs
gene_expr <- hampel_filter(gene_expr, k = 3)  # Initial outlier removal

# Iterative smoothing: rolling mean + Hampel filtering
for (outer in 1:2) {
  # Rolling mean (k = 5), keep only valid (non-NA) values
  mavg_valid <- rollmean(gene_expr, k = 5, fill = NA, align = "center")
  mavg_valid <- mavg_valid[!is.na(mavg_valid)]
  gene_expr <- mavg_valid
  
  for (inner in 1:5) {
    gene_expr <- hampel_filter(gene_expr, k = 50)
    gene_expr <- hampel_filter(gene_expr, k = 3)
  }
}

# Count valid (non-NA, non-zero) values after preprocessing
valid_count <- sum(!is.na(gene_expr) & gene_expr != 0)
valid_count

# ========== 4. Build plotting data frame from preprocessed gene_expr ==========
plot_df <- data.frame(
  Cell_Index = seq_along(gene_expr),
  Expression = gene_expr
)

# ========== 5. Nature/Science-style theme ==========
nature_theme <- function() {
  theme_classic() +
    theme(
      text = element_text(family = "sans"),
      axis.title.x = element_text(size = 35, face = "bold", color = "black"),
      axis.title.y = element_text(size = 35, face = "bold", color = "black"),
      axis.text.x  = element_text(size = 30, face = "bold", color = "black"),
      axis.text.y  = element_text(size = 30, face = "bold", color = "black"),
      axis.line = element_line(linewidth = 2),
      axis.ticks = element_line(linewidth = 2),
      axis.ticks.length = unit(0.25, "cm"),
      plot.margin = unit(c(0.3, 0.3, 0.3, 0.3), "cm")
    )
}

# ========== 6. Plot ==========
p <- ggplot(plot_df, aes(x = Cell_Index, y = Expression)) +
  geom_point(color = "#4682B4", size = 4, alpha = 1) +
  labs(
    x = "DPP",
    y = "Expression"
  ) +
  scale_x_continuous(expand = c(0.03, 0)) +
  scale_y_continuous(expand = c(0.02, 0)) +
  nature_theme()

print(p)