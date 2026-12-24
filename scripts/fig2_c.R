library(rEDM)
library(compiler)
source("calculate_dev.R")
library(ggplot2)
library(zoo)

# Fold bifurcation with a time-varying parameter ga
fold <- function(t_end = 1e6, ga_min = 0, ga_max = 80,
                 la = 0.02, k = 0.8, sigma = 0.5, dt = 0.01) {
  
  # Pre-allocate full-length vectors
  fold_ts_A <- numeric(t_end)
  fold_ts_B <- numeric(t_end)
  ga_vec <- numeric(t_end)   # Store ga at each time step
  
  # Initial conditions
  fold_ts_A[1] <- 0
  fold_ts_B[1] <- 87.42558
  ga <- ga_min
  d_ga <- (ga_max - ga_min) / t_end  # Increment per step
  
  for (i in 2:t_end) {
    A <- fold_ts_A[i - 1]
    B <- fold_ts_B[i - 1]
    
    # Update state variables
    fold_ts_A[i] <- A + (ga * (la + ((1 - la) / (1 + (B / 29)^2))) - k * A) * dt + sigma * rnorm(1) * dt
    fold_ts_B[i] <- B + (70 * (la + ((1 - la) / (1 + (A / 29)^2))) - k * B) * dt + sigma * rnorm(1) * dt
    
    ga <- ga + d_ga
    ga_vec[i] <- ga
  }
  
  # Downsample to 1e4 points using evenly spaced integer indices
  idx <- round(seq(1, t_end, length.out = 1e4))
  
  # Return downsampled A, B and the corresponding ga values
  return(list(
    A = fold_ts_A[idx],
    B = fold_ts_B[idx],
    ga = ga_vec[idx],
    time = seq(0, t_end * dt, length.out = length(idx))  # Real time (0 ~ 1e4)
  ))
}

# Generate data with default parameters
set.seed(123)
data <- fold()

# Extract data
time <- data$time
A <- data$A
B <- data$B
ga <- data$ga

# ========== 1. Compute DEV for B ==========
dev_result <- DEV(B, E = 2,
                  tau = -1,
                  theta = seq(0, 2.5, 0.5),
                  winsize = 250,
                  stepsize = 50)

# ========== 2. Extract DEV absolute value and map to time / ga ==========
center_idx <- dev_result[, "t"]       # Window center index
dev_abs    <- dev_result[, "|DEV|"]   # Absolute value of DEV

time_center <- data$time[center_idx]  # Map center index to time
ga_center   <- data$ga[center_idx]    # Map center index to ga

# Keep only points with ga <= 78
keep_idx <- ga_center <= 78
time_center <- time_center[keep_idx]
dev_abs     <- dev_abs[keep_idx]
ga_center   <- ga_center[keep_idx]

# Time-axis position corresponding to ga = 78
x_78 <- time_center[which.min(abs(ga_center - 78))]

# ========== 3. Plotting parameters ==========
par(
  font.lab  = 2,           # Bold axis labels
  font.axis = 2,           # Bold axis tick labels
  cex.main  = 4.5,         # Main title size
  cex.lab   = 4.0,         # Axis label size
  cex.axis  = 3.5,         # Axis tick label size
  mar = c(8.5, 9.0, 8.5, 3.5),  # Margins: bottom, left, top, right
  mgp = c(3.5, 1, 0),      # Distance for title, tick labels, axis line
  bg  = "white"
)

# Empty plot frame
plot(time_center, dev_abs, type = "n",
     xaxt = "n",
     yaxt = "n",
     xlab = "",
     ylab = "",
     ylim = c(0.2, 1))

# DEV curve
lines(time_center, dev_abs, col = "#377EB8", lwd = 7)

# Horizontal reference line at y = 1
abline(h = 1, lty = 2, col = "#E41A1C", lwd = 6)

# ========== 4. Bottom X-axis: Time ==========
time_ticks <- c(0, 5000, 10000)
axis(side = 1, at = time_ticks, labels = time_ticks,
     lwd = 5, lwd.ticks = 5, mgp = c(3.5, 2, 0))
mtext("Time", side = 1, line = 5.5, cex = 4.0, font = 2)

# ========== 5. Y-axis ==========
axis(side = 2, at = seq(0.2, 1, by = 0.4),
     lwd = 5, lwd.ticks = 5, las = 1)
mtext("|DEV|", side = 2, line = 5.5, cex = 4.0, font = 2)

# ========== 6. Top X-axis: Control Parameter ga ==========
t_min <- min(time_ticks)
t_max <- max(time_ticks)

ga_ticks <- seq(0, 80, by = 20)
x_at_ga <- t_min + (ga_ticks - 0) / (80 - 0) * (t_max - t_min)

axis(side = 3, at = x_at_ga, labels = ga_ticks,
     lwd = 5, lwd.ticks = 5)
mtext(expression(bold(paste("Parameter ", bolditalic(g[a])))),
      side = 3, line = 5, cex = 4.0)

# ========== 7. Vertical dashed line at ga = 78 ==========
abline(v = x_78, lty = 2, col = "darkgreen", lwd = 6)

# Thicken the outer box frame
box(lwd = 5, col = "black")