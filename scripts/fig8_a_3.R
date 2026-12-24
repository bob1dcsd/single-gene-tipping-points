library(rEDM)
library(compiler)
source("calculate_dev.R")
library(ggplot2)
library(zoo)
source("hampel_filter.R")

# ========== 1. Read gene expression data ==========
gene_data <- read.csv("data/trunk_cells_all_genes_sorted.csv")

# ========== 2. Select gene and extract expression ==========
# Change gene_name to analyze a different gene (e.g., "MPO")
gene_name <- "MPO"
gene_expr <- gene_data[[gene_name]]

# ========== 3. Preprocess gene_expr ==========
gene_expr <- gene_expr[800:1200]                              # Slice target cell range
gene_expr <- gene_expr[gene_expr != 0 & !is.na(gene_expr)]    # Remove zeros and NAs
gene_expr <- hampel_filter(gene_expr, k = 3)                  # Initial outlier removal

# Iterative smoothing: rolling mean + Hampel filtering
for (outer in 1:2) {
  mavg_valid <- rollmean(gene_expr, k = 5, fill = NA, align = "center")
  mavg_valid <- mavg_valid[!is.na(mavg_valid)]
  gene_expr <- mavg_valid
  
  for (inner in 1:5) {
    gene_expr <- hampel_filter(gene_expr, k = 50)
    gene_expr <- hampel_filter(gene_expr, k = 3)
  }
}

# ========== 4. Compute slide-window variance ==========
window_width <- 200
step_size    <- 20

if (length(gene_expr) < window_width) {
  stop("length(gene_expr) must be >= window_width")
}

rolling_var_right <- rollapply(gene_expr,
                               width = window_width,
                               FUN = var,
                               by = step_size,
                               align = "right")

end_indices <- seq(from = window_width, to = length(gene_expr), by = step_size)

# ========== 5. Build plotting data frame ==========
plot_df <- data.frame(
  Index = end_indices,
  Var   = rolling_var_right
)

# ========== 6. Y-axis ticks ==========
y_ticks <- c(7, 9, 11, 13)

# ========== 7. Plot ==========
p <- ggplot() +
  # Dashed connecting line
  geom_line(data = plot_df, aes(x = Index, y = Var),
            linetype = "dashed", color = "#2E7D32", linewidth = 3) +
  # Hollow white circles with green border
  geom_point(data = plot_df, aes(x = Index, y = Var),
             shape = 21, fill = "white", color = "#2E7D32",
             size = 5, stroke = 3) +
  # X-axis: fixed display window (NOTE: this drops data outside 180-415)
  scale_x_continuous(
    breaks = c(200, 300, 400),
    limits = c(180, 415),
    expand = c(0.02, 0)
  ) +
  # Y-axis: tick positions + expansion
  scale_y_continuous(
    breaks = y_ticks,
    expand = c(0.02, 0.01)
  ) +
  # Display range set without dropping data
  coord_cartesian(ylim = c(7, 14)) +
  labs(x = "DPP", y = "Variance") +
  theme_classic() +
  theme(
    text = element_text(family = "sans"),
    axis.title.x = element_text(size = 50, face = "bold", color = "black"),
    axis.title.y = element_text(size = 50, face = "bold", color = "black"),
    axis.text.x  = element_text(size = 50, face = "bold", color = "black",
                                vjust = 1,
                                margin = margin(t = 10)),
    axis.text.y  = element_text(size = 50, face = "bold", color = "black"),
    axis.line         = element_line(linewidth = 3.0),
    axis.ticks        = element_line(linewidth = 3.0),
    axis.ticks.length = unit(0.25, "cm"),
    plot.margin       = unit(c(0.3, 0.3, 0.3, 0.3), "cm")
  )

print(p)