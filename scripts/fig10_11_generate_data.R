library(rEDM)
library(compiler)
source("calculate_dev.R")
library(ggplot2)
library(zoo)
source("hampel_filter.R")

# ========== 1. Read gene expression data ==========
gene_data <- read.csv("data/trunk_cells_all_genes_sorted.csv")

# ========== 2. Select gene and extract expression ==========
# Change gene_name to analyze a different gene (e.g., "CEBPA")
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

# ========== 4. Create output directory ==========
dir.create("data/sensitivity_anal", showWarnings = FALSE, recursive = TRUE)

# ========== 5. Generate sensitivity-analysis CSVs ==========
# File naming must match the reading loop:
#   data/sensitivity_anal/MPO{E}{tau}.csv   with E in 1:20, tau in -1:-10
for (E in 1:20) {
  for (tau in -1:-10) {
    tryCatch({
      # Compute DEV for this (E, tau) combination
      dev_res <- DEV(gene_expr,
                     E = E,
                     tau = tau,
                     theta = seq(0, 2.5, 0.5),
                     winsize = 300,
                     stepsize = 5)
      
      # Write CSV with row names so read.csv(..., row.names = 1) can restore it
      write.csv(dev_res,
                paste0("data/sensitivity_anal/MPO", E, tau, ".csv"),
                row.names = TRUE)
      message("Saved: E = ", E, ", tau = ", tau)
    }, error = function(e) {
      # Skip combinations that fail (e.g., embedding length too large)
      message("Failed for E = ", E, ", tau = ", tau, ": ", conditionMessage(e))
    })
  }
}