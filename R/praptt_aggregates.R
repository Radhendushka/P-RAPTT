## P-RAPTT: A Correction to RAPTT via Permutation Calibration
## Radhendushka Srivastava | Department of Mathematics, IIT Bombay
## [A4] Common observed/reference aggregate computation:
## manuscript equations (4), (22)-(25) and Algorithm 1.
## Input: X,Y,k,m,projection and the allocation matrix g.
## For each i, use the same R_i for ALL B+1 allocations. The thin QR
## of W_c R_i, where W_c = H_N W and H_N = I_N - 1_N 1_N^T/N,
## produces Q_i. With U_i=Q_i^T A,
## compute omega for all allocations simultaneously, then transform
## to projected F upper tails and accumulate their sums over i.
## Output: B+1 averaged scores; the first is the observed RAPTT score.
## Stop on numerical rank deficiency or invalid omega; no silent clipping
## or resampling of a failed projection. No calibration is performed here.

praptt_aggregates <- function(X, Y, k, m, projection, g) {
  n1 <- nrow(X); n2 <- nrow(Y); N <- n1 + n2; n <- N - 2L
  p <- ncol(X); kappa <- as.double(n1) * n2 / N
  stopifnot(is.matrix(X), is.matrix(Y), n1 >= 2, n2 >= 2, ncol(Y) == p,
            all(is.finite(X)), all(is.finite(Y)),
            length(k) == 1L, k >= 1, k < min(n, p), k == floor(k),
            length(m) == 1L, m >= 1, m == floor(m),
            length(projection) == 1L, projection %in% c("haar", "permuted_block"))
  W <- rbind(X, Y)
  W_c <- sweep(W, 2, colMeans(W), "-")
  A <- allocation_contrasts(g, n1, n2)
  theta_sum <- numeric(ncol(A))

  for (i in seq_len(m)) {
    # Section 7.1: generate the selected orthonormal projection.
    R_i <- if (projection == "haar") raptt_projection_haar(p, k) else
      raptt_projection_permuted_block(p, k)

    # Equation (23): thin QR of H_N W R_i; column pivoting preserves its span.
    Z_i <- W_c %*% R_i
    QR_i <- qr(Z_i, LAPACK = TRUE)
    K_i <- qr.R(QR_i)
    diagonal <- abs(diag(K_i))
    # Numerical rank safeguard for the centered projected data.
    if (max(diagonal) == 0 ||
        min(diagonal)/max(diagonal) < 64*.Machine$double.eps*N)
      stop("Centered projected data are numerically rank deficient.")
    Q_i <- qr.Q(QR_i)

    # Equation (25) and Algorithm 1: all B+1 quadratic forms at once.
    U_i <- crossprod(Q_i, A)
    omega <- kappa * colSums(U_i^2)
    
    # Guard against a singular or numerically near-singular
    # projected within-group covariance matrix.
    omega_tol <- 64 * .Machine$double.eps * N
    
    if (any(!is.finite(omega) | omega < 0 |
            1 - omega <= omega_tol))
      stop("Numerical failure: omega outside [0,1) or too close to 1.")

    # Equations (22), (4): T^2 = n*omega/(1-omega), then F upper tail.
    x <- (n-k+1)/k * omega/(1-omega)
    theta <- pf(x, df1 = k, df2 = n-k+1, lower.tail = FALSE)
    if (any(!is.finite(theta) | theta < 0 | theta > 1))
      stop("Invalid projected p-value.")
    theta_sum <- theta_sum + theta
  }
  # Accumulate over projections, not an m by (B+1) array.
  theta_sum/m
}
