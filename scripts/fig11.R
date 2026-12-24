# ============================================================
# Kendall's tau heatmap (center = 0)
# ============================================================
library(ggplot2)
library(reshape2)

# ==========  Read sensitivity-analysis CSVs ==========
for (E in 1:20) {
  for (tau in -1:-10) {
    tryCatch({
      assign(paste0("discrete_fold", E, -tau),
             read.csv(paste0("data/sensitivity_anal/MPO", E, tau, ".csv"),
                      row.names = 1),
             envir = .GlobalEnv)
    }, error = function(e) {})
  }
}

# ========== 1. Kendall's tau heatmap function ==========
kendall_tau_heatmap <- function(bifurcation, nE = 20, nTau = 10) {
  
  # Journal-style theme (defined inside for independence)
  theme_journal <- function(base_size = 20) {
    theme_minimal(base_size = base_size) +
      theme(
        panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(),
        axis.line  = element_line(colour = "black", linewidth = 1.5),
        axis.ticks = element_line(colour = "black", linewidth = 1.5),
        axis.ticks.length = unit(0.15, "cm"),
        axis.text  = element_text(color = "black", size = rel(1.4), face = "bold"),
        axis.title = element_text(size = rel(1.4), face = "bold"),
        legend.title = element_text(
          size   = rel(1.4),
          face   = "bold",
          margin = margin(b = 30)
        ),
        legend.text  = element_text(size = rel(1.4), face = "bold"),
        legend.key.size = unit(1.2, "cm"),
        legend.position = "right",
        legend.justification = "center",
        plot.background = element_blank(),
        panel.border = element_blank(),
        strip.background = element_blank(),
        plot.margin = margin(5, 5, 5, 5)
      )
  }
  
  # ---------- Extract data into an E x tau matrix ----------
  kendall_mat <- matrix(NA, nrow = nE, ncol = nTau,
                        dimnames = list(paste0("E", 1:nE),
                                        paste0("tau", -1:-nTau)))
  
  for (E in 1:nE) {
    for (tau_idx in 1:nTau) {
      tryCatch({
        # Look up the global object (e.g., discrete_fold11) explicitly
        DEV_values <- get(paste0(bifurcation, E, tau_idx),
                          envir = .GlobalEnv)
        # Kendall's tau between t (column 1) and |DEV| (column 2)
        kendall_mat[E, tau_idx] <- cor(DEV_values[, 1], DEV_values[, 2],
                                       method = "kendall")
      }, error = function(e) { NA })
    }
  }
  
  # ---------- Transpose and reshape to long format ----------
  kendall_mat_T <- t(kendall_mat)
  rownames(kendall_mat_T) <- paste0("\u03c4", -1:-nTau)
  colnames(kendall_mat_T) <- 1:nE
  
  df <- melt(kendall_mat_T, varnames = c("tau", "E"), value.name = "K_tau")
  
  # Order tau levels so tau-1 sits at the bottom
  df$tau <- factor(df$tau, levels = paste0("\u03c4", -1:-nTau))
  df$E <- as.numeric(as.character(df$E))
  
  # ---------- Fixed color range ----------
  min_val <- -1
  max_val <- 1
  
  # ---------- Draw heatmap ----------
  p <- ggplot(df, aes(x = E, y = tau, fill = K_tau)) +
    geom_tile(color = NA, width = 1, height = 1) +
    scale_fill_gradient2(
      low = "#2166AC",
      mid = "#F7F7F7",
      high = "#B2182B",
      midpoint = 0,
      limits = c(min_val, max_val),
      na.value = "gray70",
      name = expression(bold(K[tau]))
    ) +
    scale_y_discrete(labels = 1:nTau) +
    labs(x = "E", y = expression(bold(tau))) +
    theme_journal() +
    guides(fill = guide_colorbar(
      barwidth = 1,
      barheight = 15,
      title.position = "top",
      title.hjust = 0.5
    ))
  
  print(p)
  invisible(p)
}

# ========== 2. Draw heatmap ==========
p <- kendall_tau_heatmap("discrete_fold")



