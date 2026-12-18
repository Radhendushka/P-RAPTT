## P-RAPTT: A Correction to RAPTT via Permutation Calibration
## Radhendushka Srivastava | Department of Mathematics, IIT Bombay
## [A5] Matched RAPTT/P-RAPTT comparison, manuscript equation (10)
## and Section 7.2.
## Both procedures share X,Y and the same realized projection collection.
## rho = 1 + number of reference aggregates <= the observed aggregate;
## vartheta_B = rho/(B+1). Reject P-RAPTT when vartheta_B <= alpha.
## Reject RAPTT only when the observed aggregate is strictly below the
## externally calibrated u_alpha. The cutoff is required by THIS paired
## comparison interface; it is not needed for P-RAPTT itself.
## Optional g and starting RNG states are for exact replay; setting a state
## changes R's global RNG state. Use praptt_test() for P-RAPTT alone.

praptt_one_run <- function(X, Y, k, m, B, projection, u_alpha,
                           alpha = 0.05, g = NULL,
                           allocation_state = NULL, projection_state = NULL) {
  stopifnot(length(alpha) == 1L, is.finite(alpha), alpha > 0, alpha < 1,
            length(u_alpha) == 1L, is.finite(u_alpha), u_alpha >= 0, u_alpha <= 1,
            length(B) == 1L, is.finite(B), B >= 1, B == floor(B))
  if (is.null(g)) {
    if (!is.null(allocation_state))
      assign(".Random.seed", allocation_state, envir = .GlobalEnv)
    g <- sample_allocations(nrow(X), nrow(Y), B)
  }
  stopifnot(ncol(g) == B + 1L)
  if (!is.null(projection_state))
    assign(".Random.seed", projection_state, envir = .GlobalEnv)
  theta_bar_m <- praptt_aggregates(X, Y, k, m, projection, g)
  theta_bar_m_g0 <- theta_bar_m[1L]
  rho <- 1L + sum(theta_bar_m[-1L] <= theta_bar_m_g0)
  vartheta_B <- rho/(B+1L)
  list(theta_bar_m_g0 = theta_bar_m_g0, theta_bar_m = theta_bar_m,
       rho = as.integer(rho), vartheta_B = vartheta_B,
       u_alpha = u_alpha, reject_RAPTT = theta_bar_m_g0 < u_alpha,
       reject_PRAPTT = vartheta_B <= alpha,
       ties_g0 = sum(theta_bar_m[-1L] == theta_bar_m_g0))
}
