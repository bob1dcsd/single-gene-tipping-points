hampel_filter <- function(x, k , t0 = 3) {
  n <- length(x)
  y <- x
  for (i in 1:n) {
    window_start <- max(1, i - k)
    window_end <- min(n, i + k)
    window <- x[window_start:window_end]
    med <- median(window, na.rm = TRUE)
    mad <- 1.4826 * median(abs(window - med), na.rm = TRUE)
    if (abs(x[i] - med) > t0 * mad) {
      y[i] <- med
    }
  }
  return(y)
}