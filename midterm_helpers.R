
# === Stats Helper ===
stats_fn <- function(R) {
  m <- mean(R, na.rm = TRUE)
  s <- sd(R, na.rm = TRUE)
  
  c(
    mean   = m * 252,
    sd     = s * sqrt(252),
    sharpe = (m / s) * sqrt(252)
  )
}


# === Security Selector ===
run_momentum <- function(R, ep,
                         lookback_months = 12,
                         top = TRUE,
                         vol_target = FALSE,
                         target_vol = 0.20) {
  
  W <- matrix(0, nrow(R), ncol(R), dimnames = list(NULL, colnames(R)))
  target_daily <- target_vol / sqrt(252)
  
  start <- lookback_months + 1
  
  for (i in start:(length(ep) - 1)) {
    
    t_me <- ep[i]
    
    # --- selection window ---
    R_lb <- R[(ep[i - lookback_months] + 1):t_me, ]
    sharpe <- colMeans(R_lb) / apply(R_lb, 2, sd)
    
    idx <- order(sharpe, decreasing = top)[1:3]
    
    rows <- (ep[i] + 1):ep[i + 1]
    
    if (!vol_target) {
      
      # --- equal weight ---
      W[rows, idx] <- 1/3
      
    } else {
      
      # --- daily vol targeting ---
      for (t in rows) {
        if (t > 63) {
          R_3m <- R[(t - 62):t, idx]
          Sigma <- cov(R_3m)
          
          w_eq <- rep(1/3, 3)
          vol <- sqrt(t(w_eq) %*% Sigma %*% w_eq)
          
          W[t, idx] <- as.numeric(target_daily / vol) * w_eq
        }
      }
    }
  }
  
  W_xts <- xts(W, index(R))
  R_ptf <- xts(rowSums(W_xts * R), index(R))
  R_ptf[rowSums(W_xts) > 0]
}