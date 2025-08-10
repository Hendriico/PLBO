#' Self-Loss Utility for Bayesian Logistic Regression
#'
#' @param d 
#' @param B 
#' @param inner_B 
#' @param temps_n 
#'
#' @return
#' @export
#'
#' @examples


utillr <-  function(d, B=100, temps_n = 50, inner_B = 10000){
  
  low <- c(-3, 4, 5, -6, -2.5)
  upp <- c(3, 10, 11, 0, 3.5)
  sam <- matrix(runif(n = 2 * B * 5), ncol = 5)
  for (jj in 1:5) {
    sam[, jj] <- sam[, jj] * (upp[jj] - low[jj]) + low[jj] 
  }
  x <- cbind(1, d)
  n1 <- nrow(x)
  rho <- 1/(1 + exp(-sam %*% t(x)))
  y <- matrix(rbinom(n = n1 * B, size = 1, prob = as.vector(rho[1:B, ])), ncol = n1)
  Z <- dbinom(x = y, size = 1, prob = rho[1:B, ], log = TRUE)
  rsll <- rowSums(Z)
  
  temps <- seq(0,1, length.out = temps_n)
  n_reps = ceiling(inner_B/temps_n)
  beta_0 <- (low+upp)/2
  MY3 <- utilsig(rho[-(1:B),], low, upp, x, temps, beta_0, n_reps)
  
  eval <- rsll - MY3
  eval
  
}