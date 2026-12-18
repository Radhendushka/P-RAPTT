## [I3] P-RAPTT for one observed pair of datasets, without a RAPTT cutoff.
## Manuscript equations (8)-(10), (22)-(25), Algorithm 1.
## Uses the effective allocation sampler and common aggregate calculation.
## The permutation rank uses the weak comparison in equation (10).
## Control randomness with set.seed() before calling this function.
praptt_test <- function(X, Y, k, m, B, projection = "haar", alpha = 0.05) {
  ## [I3a] Validate data, parameters and reference count.
  check_test_data(X, Y)
  n1 <- nrow(X); n2 <- nrow(Y); p <- ncol(X)
  check_test_settings(n1, n2, p, k, m, projection, alpha)
  if (!is.numeric(B) || is.complex(B) || length(B) != 1L ||
      !is.finite(B) || B < 1 || B != floor(B) || B >= .Machine$integer.max)
    stop("B must be a positive integer scalar smaller than the integer limit.")
  if (alpha < 1/(B+1)) warning("B is too small to attain rejection at this alpha.")
  ## [I3b] Draw distinct effective allocations and compute common scores.
  g <- sample_allocations(n1, n2, B)
  theta_bar_m <- praptt_aggregates(X, Y, k, m, projection, g)
  ## [I3c] Permutation rank, calibrated p-value and decision (equation 10).
  theta_bar_m_g0 <- theta_bar_m[1L]
  rho <- 1L + sum(theta_bar_m[-1L] <= theta_bar_m_g0)
  vartheta_B <- rho/(B+1L)
  list(method = "P-RAPTT", theta_bar_m_g0 = theta_bar_m_g0,
       theta_bar_m = theta_bar_m, rho = as.integer(rho),
       vartheta_B = vartheta_B, reject_PRAPTT = vartheta_B <= alpha,
       ties_g0 = sum(theta_bar_m[-1L] == theta_bar_m_g0),
       n1 = n1, n2 = n2, p = p, k = k, m = m, B = B,
       projection = projection, alpha = alpha)
}
