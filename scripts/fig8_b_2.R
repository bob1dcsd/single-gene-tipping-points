library(rEDM)
library(compiler)
source("calculate_dev.R")
library(ggplot2)
library(zoo)
source("hampel_filter.R")

# ========== 1. Slide-window lag-1 autocorrelation function ==========
slide_autocorr <- function(x, window_size, step = window_size, tau) {
  # x: numeric vector (zeros/NAs already removed)
  # window_size: number of original points per window
  # step: number of points to shift the window each iteration
  # tau: take every tau-th point inside each window (positive integer)
  
  n <- length(x)
  if (window_size < 2) stop("window_size must be at least 2")
  if (tau < 1 || tau != as.integer(tau)) stop("tau must be a positive integer")
  if (n < window_size) stop("length(x) must be >= window_size")
  
  start_pos <- seq(1, n - window_size + 1, by = step)
  autocorr_vals <- numeric(length(start_pos))
  
  for (i in seq_along(start_pos)) {
    idx <- start_pos[i]:(start_pos[i] + window_size - 1)
    window_data <- x[idx]
    
    # Subsample every tau-th point
    sub_idx <- seq(1, length(window_data), by = tau)
    subseq <- window_data[sub_idx]
    
    if (length(subseq) < 2) {
      autocorr_vals[i] <- NA
    } else {
      ac <- cor(subseq[-length(subseq)], subseq[-1], use = "complete.obs")
      autocorr_vals[i] <- ac
    }
  }
  
  # Use the window end index as the x-coordinate
  end_pos <- start_pos + window_size - 1
  data.frame(center = end_pos, autocorr = autocorr_vals)
}

# ========== 2. Read gene expression data ==========
gene_data <- read.csv("data/trunk_cells_all_genes_sorted.csv")

# ========== 3. Select gene and extract expression ==========
# Change gene_name to analyze a different gene (e.g., "MPO")
gene_name <- "SFPI1"
gene_expr <- gene_data[[gene_name]]

# ========== 4. Preprocess gene_expr ==========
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

# ========== 5. Compute slide-window lag-1 autocorrelation ==========
result <- slide_autocorr(gene_expr, window_size = 100, step = 5, tau = 1)

# ========== 6. Build plotting data frame ==========
plot_df <- data.frame(
  Index = result$center,
  Lag1  = result$autocorr
)

# ========== 7. Y-axis ticks ==========
y_ticks <- c(0.92, 0.93, 0.94, 0.95)

# ========== 8. Plot ==========
p <- ggplot() +
  # Dashed connecting line
  geom_line(data = plot_df, aes(x = Index, y = Lag1),
            linetype = "dashed", color = "#6A5182", linewidth = 3) +
  # Hollow white circles with purple border
  geom_point(data = plot_df, aes(x = Index, y = Lag1),
             shape = 21, fill = "white", color = "#6A5182",
             size = 5, stroke = 3) +
  # X-axis: fixed display window (NOTE: this drops data outside 90-265)
  scale_x_continuous(
    breaks = c(100, 175, 250),
    limits = c(90, 265),
    expand = c(0.02, 0)
  ) +
  # Y-axis: tick positions + expansion
  scale_y_continuous(
    breaks = y_ticks,
    expand = expansion(mult = c(0.02, 0.03))
  ) +
  # Display range set without dropping data
  coord_cartesian(ylim = c(0.92, 0.95)) +
  labs(x = "DPP", y = "Lag-1") +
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
