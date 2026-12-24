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
#bifurcation parameter ga=78
x_78 <- time[which.min(abs(ga - 78))]

# ---- Plotting parameters: unified style ----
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
plot(time, A, type = "n",
     xaxt = "n",
     yaxt = "n",
     xlab = "",
     ylab = "",
     ylim = c(0, 90),
     xlim = range(time))

# A in red, B in blue, thick lines
lines(time, A, col = "#E41A1C", lwd = 7)
lines(time, B, col = "#377EB8", lwd = 7)

# Vertical dashed line at ga = 78
abline(v = x_78, lty = 2, col = "darkgreen", lwd = 6)

# ========== Bottom X-axis: Time ==========
time_ticks <- c(0, 5000, 10000)

# Draw only axis line and tick marks, without labels
axis(side = 1, at = time_ticks, labels = FALSE,
     lwd = 5, lwd.ticks = 5)

# Draw tick labels separately with mtext for flexible line spacing
mtext(text = time_ticks, side = 1, at = time_ticks,
      line = 2.0, cex = 3.5, font = 2)

# Y-axis tick labels
axis(side = 2, at = c(0, 30, 60, 90),
     labels = c(0, 30, 60, 90),
     lwd = 5, lwd.ticks = 5, las = 1)

mtext("Time", side = 1, line = 5.5, cex = 4.0, font = 2)

# ========== Top X-axis: Control Parameter ga ==========
t_min <- min(time_ticks)
t_max <- max(time_ticks)

ga_ticks <- seq(0, 80, by = 20)
x_at_ga <- t_min + (ga_ticks - 0) / (80 - 0) * (t_max - t_min)

axis(side = 3, at = x_at_ga, labels = ga_ticks,
     lwd = 5, lwd.ticks = 5)
mtext(expression(bold(paste("Parameter ", bolditalic(g[a])))), side = 3, line = 5, cex = 4.0)

# ========== Y-axis title ==========
mtext("Expression", side = 2, line = 6.0, cex = 4.0, font = 2)

# Thicken the outer box frame
box(lwd = 5, col = "black")