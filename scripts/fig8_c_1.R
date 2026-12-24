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
gene_name <- "CEBPA"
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

# ========== 4. Compute DEV with replicates ==========
replicates <- 1

for (i in 1:replicates) {
  print(i)
  assign(
    paste0(gene_name, i),
    DEV(gene_expr, E = 10,
        tau = -1, theta = seq(0, 2.5, 0.5),
        winsize =100, stepsize = 5))
}

# Average DEV across replicates
fold_DEV_sum <- 0
for (i in 1:replicates) {
  fold_DEV_sum <- fold_DEV_sum + get(paste0(gene_name, i))
}
fold_DEV_mean <- fold_DEV_sum / replicates

# ========== 5. Compute x-axis coordinates ==========
# offset = 0: x-axis directly uses DEV window-center indices
offset <- 0
x_original <- fold_DEV_mean[, 1] + offset

# ========== 6. Build plotting data frame ==========
plot_df <- data.frame(
  Index = x_original,
  DEV   = fold_DEV_mean[, 2]
)

# Mark the maximum point
max_idx <- which.max(plot_df$DEV)
plot_df$is_max <- FALSE
plot_df$is_max[max_idx] <- TRUE

# ========== 7. LOWESS smoothing ==========
fit    <- lowess(x_original, fold_DEV_mean[, 2], f = 0.3)
fit_df <- data.frame(Index = fit$x, DEV = fit$y)

# ========== 8. Y-axis ticks ==========
y_ticks <- c(0.92, 0.96, 1.00)

# ========== 9. Plot ==========
p <- ggplot() +
  # Regular points: hollow white circles with black border
  geom_point(data = plot_df[!plot_df$is_max, ],
             aes(x = Index, y = DEV),
             shape = 21, fill = "white", color = "black",
             size = 5, stroke = 3) +
  # Maximum point
  geom_point(data = plot_df[plot_df$is_max, ],
             aes(x = Index, y = DEV),
             shape = 21, fill = "white", color = "black",
             size = 5, stroke = 3) +
  # LOWESS fit line
  geom_line(data = fit_df, aes(x = Index, y = DEV),
            color = "black", linewidth = 3) +
  # X-axis: fixed display window
  scale_x_continuous(
    breaks = c(100, 125, 150),
    limits = c(95, 155),
    expand = c(0.02, 0)
  ) +
  # Y-axis: no limits here; display range set by coord_cartesian
  scale_y_continuous(
    breaks = y_ticks,
    expand = c(0.02, 0.01)
  ) +
  # Set display range without dropping data (curve stays continuous)
  coord_cartesian(ylim = c(min(plot_df$DEV), 1)) +
  labs(x = "DPP", y = "|DEV|") +
  theme_classic() +
  theme(
    text = element_text(family = "sans"),
    axis.title.x = element_text(size = 50, face = "bold", color = "black"),
    axis.title.y = element_text(size = 50, face = "bold", color = "black"),
    axis.text.x  = element_text(size = 50, face = "bold", color = "black",
                                vjust = 1,
                                margin = margin(t = 10)),
    axis.text.y  = element_text(size = 50, face = "bold", color = "black",
                                hjust = 1,
                                margin = margin(r = 8)),
    axis.line         = element_line(linewidth = 3.0),
    axis.ticks        = element_line(linewidth = 3.0),
    axis.ticks.length = unit(0.25, "cm"),
    plot.margin       = unit(c(0.3, 0.3, 0.3, 0.3), "cm")
  )

print(p)

