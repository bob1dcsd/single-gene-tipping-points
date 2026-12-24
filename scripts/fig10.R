library(ggplot2)
library(reshape2)

# ========== 1. Heatmap of transition-point |DEV| ==========
transition_point_heatmap <- function(bifurcation,
                                     nE = 20, nTau = 10,
                                     center = 1,
                                     limits = c(0.8, 1.1)) {
  
  # Build DEV matrix: rows = E, columns = tau
  DEV_mat <- matrix(NA, nrow = nE, ncol = nTau,
                    dimnames = list(paste0("E", 1:nE),
                                    paste0("tau", -1:-nTau)))
  
  for (E in 1:nE) {
    for (tau_idx in 1:nTau) {
      tryCatch({
        # Look up the global object (e.g., discrete_fold11) explicitly
        DEV_values <- get(paste0(bifurcation, E, tau_idx),
                          envir = .GlobalEnv)
        DEV_mat[E, tau_idx] <- DEV_values[nrow(DEV_values), 2]
      }, error = function(e) { NA })
    }
  }
  
  # Transpose and reshape to long format
  DEV_mat_T <- t(DEV_mat)
  rownames(DEV_mat_T) <- paste0("\u03c4", -1:-nTau)
  colnames(DEV_mat_T) <- 1:nE
  
  df <- melt(DEV_mat_T, varnames = c("tau", "E"), value.name = "DEV")
  # Order tau levels so tau-1 sits at the bottom
  df$tau <- factor(df$tau, levels = paste0("\u03c4", -1:-nTau))
  df$E <- as.numeric(as.character(df$E))
  
  # Fixed color range
  min_val <- limits[1]
  max_val <- limits[2]
  
  # Journal-style theme
  theme_journal <- function(base_size = 20) {
    theme_minimal(base_size = base_size) +
      theme(
        panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(),
        axis.line = element_line(colour = "black", linewidth = 1.5),
        axis.ticks = element_line(colour = "black",  linewidth = 1.5),
        axis.ticks.length = unit(0.15, "cm"),
        axis.text  = element_text(color = "black", size = rel(1.4), face = "bold"),
        axis.title = element_text(size = rel(1.4), face = "bold"),
        legend.title = element_text(size = rel(1.4), face = "bold"),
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
  
  # Draw heatmap
  p <- ggplot(df, aes(x = E, y = tau, fill = DEV)) +
    geom_tile(color = NA, width = 1, height = 1) +
    scale_fill_gradient2(
      low = "#2166AC",
      mid = "#F7F7F7",
      high = "#B2182B",
      midpoint = center,
      limits = c(min_val, max_val),
      na.value = "gray70",
      name = "DEV"
    ) +
    # Y-axis tick labels: 1, 2, ..., nTau
    scale_y_discrete(labels = 1:nTau) +
    labs(x = "E", y = expression(tau)) +
    theme_journal() +
    guides(fill = guide_colorbar(barwidth = 1, barheight = 15))
  
  print(p)
  invisible(p)
}

# ========== 2. Read sensitivity-analysis CSVs ==========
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

# ========== 3. Draw heatmap ==========
p <- transition_point_heatmap("discrete_fold")






