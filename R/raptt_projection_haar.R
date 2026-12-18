## P-RAPTT: A Correction to RAPTT via Permutation Calibration
## Radhendushka Srivastava | Department of Mathematics, IIT Bombay
## [P1] Haar-distributed orthonormal projection, manuscript Section 7.1.
## Input: ambient dimension p and projected dimension k (1 <= k <= p).
## Output: p-by-k matrix R with R^T R = I_k.
## Draw a standard Gaussian matrix, factor it by QR, then adjust the
## column signs so that the triangular factor has positive diagonal.
## This produces the Haar projection used in the manuscript.
## The numerical rank check guards against a deficient Gaussian projection.

raptt_projection_haar <- function(p, k) {
  Z <- matrix(rnorm(p * k), p, k)
  QR <- qr(Z, LAPACK = FALSE)
  if (QR$rank != k || any(QR$pivot != seq_len(k)))
    stop("The Gaussian projection is numerically rank deficient.")
  Q <- qr.Q(QR)
  signs <- ifelse(diag(qr.R(QR)) < 0, -1, 1)
  sweep(Q, 2, signs, "*")
}
