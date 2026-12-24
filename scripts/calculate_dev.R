DEV_ <- function(raw_ts,
                 E,
                 tau,
                 theta,
                 winsize,
                 stepsize) {
  raw_ts <- as.numeric(raw_ts)
  
  # Starting index of each sliding window
  window_indices <- seq(winsize, length(raw_ts), stepsize)
  
  # Preallocate result matrix
  matrix_result <- matrix(
    NaN,
    nrow = length(window_indices),
    ncol = 4
  )
  
  # Helper: fit S-map for a given theta and return prediction correlation
  fit_smap_cor <- function(df, theta_val) {
    smap_fit <- SMap(
      dataFrame = df,
      lib = c(1, nrow(df)),
      pred = c(1, nrow(df)),
      columns = "x",
      target = "x",
      E = E,
      tau = tau,
      theta = theta_val
    )
    
    cor(
      smap_fit$predictions$Observations,
      smap_fit$predictions$Predictions,
      use = "complete.obs"
    )
  }
  
  for (index in seq_along(window_indices)) {
    j <- window_indices[index]
    
    # Extract and z-score the current window
    sliding_window <- raw_ts[(j - winsize + 1):j]
    norm_window <- (sliding_window - mean(sliding_window)) /
      sd(sliding_window)
    
    df <- data.frame(
      time = seq_along(norm_window),
      x = as.numeric(norm_window)
    )
    
    # Tune theta by maximizing S-map prediction-observation correlation
    rho_vec <- vapply(
      theta,
      function(th) fit_smap_cor(df, th),
      numeric(1)
    )
    theta_best <- theta[which.max(rho_vec)]
    
    # Refit S-map using the best theta
    smap_fit <- SMap(
      dataFrame = df,
      lib = c(1, nrow(df)),
      pred = c(1, nrow(df)),
      columns = "x",
      target = "x",
      E = E,
      tau = tau,
      theta = theta_best
    )
    
    smap_co <- smap_fit$coefficients
    n_co <- nrow(smap_co)
    
    # Columns: |lambda|, Re(lambda), Im(lambda)
    matrix_eigen <- matrix(NA, nrow = n_co, ncol = 3)
    
    if (n_co >= 2) {
      for (k in 2:n_co) {
        if (!is.na(smap_co[k, 1])) {
          # Construct local companion / Jacobian matrix
          first_row <- as.numeric(smap_co[k, 3:ncol(smap_co)])
          lower_rows <- cbind(diag(E - 1), rep(0, E - 1))
          M <- rbind(first_row, lower_rows)
          
          eig_values <- eigen(M)$values
          
          # Dominant eigenvalue: largest modulus
          lambda_dom <- eig_values[order(abs(eig_values))[E]]
          
          matrix_eigen[k, 1] <- abs(lambda_dom)
          matrix_eigen[k, 2] <- Re(lambda_dom)
          matrix_eigen[k, 3] <- Im(lambda_dom)
        }
      }
    }
    
    matrix_result[index, 1] <- j
    matrix_result[index, 2] <- mean(matrix_eigen[, 1], na.rm = TRUE)
    matrix_result[index, 3] <- mean(matrix_eigen[, 2], na.rm = TRUE)
    matrix_result[index, 4] <- mean(matrix_eigen[, 3], na.rm = TRUE)
  }
  
  colnames(matrix_result) <- c("t", "|DEV|", "Re(DEV)", "Im(DEV)")
  return(matrix_result)
}

DEV <- compiler::cmpfun(DEV_)