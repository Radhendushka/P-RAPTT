## P-RAPTT: A Correction to RAPTT via Permutation Calibration
## Radhendushka Srivastava | Department of Mathematics, IIT Bombay
## [P2] Permuted-block projection, manuscript Section 7.1.
## Input: dimensions p, k (1 <= k <= p); output: p-by-k matrix R.
## Partition p coordinates into k groups with sizes differing by at most
## one, randomly permute the coordinates, and normalize independent
## Gaussian weights within each group. Disjoint column supports give
## R^T R = I_k. This is the construction used in the manuscript.

raptt_projection_permuted_block <- function(p, k) {
  sizes <- rep(p %/% k, k)
  if (p %% k > 0) sizes[1:(p %% k)] <- sizes[1:(p %% k)] + 1
  permutation <- sample.int(p)
  weights <- rnorm(p)
  R <- matrix(0, p, k)
  first <- 1
  for (j in seq_len(k)) {
    indices <- first:(first + sizes[j] - 1)
    w <- weights[indices]
    R[permutation[indices], j] <- w / sqrt(sum(w^2))
    first <- first + sizes[j]
  }
  R
}
