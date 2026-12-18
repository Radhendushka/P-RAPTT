## P-RAPTT: A Correction to RAPTT via Permutation Calibration
## Radhendushka Srivastava | Department of Mathematics, IIT Bombay
## [A1] Observed RAPTT aggregate: manuscript equations (2), (4),
## evaluated at g0; fast computation in equations (22)-(25).
## X and Y: finite numeric matrices, observations in rows, variables in
## columns; n = n1+n2-2; the implemented restriction is k < min(n,p).
## W = rbind(X, Y) is the pooled data matrix. Define
## H_N = I_N - (1/N) * 1_N 1_N^T and W_c = H_N W.
## Subtract the pooled column means to form W_c without storing H_N.
## Use the observed contrast a_g0 and kappa=n1*n2/(n1+n2).
## For projection i, the thin QR basis of W_c R_i gives Q_i, and
## omega=kappa*||Q_i^T a_g0||^2; T^2=n*omega/(1-omega).
## The F upper-tail transformation gives the projected p-value.
## Return the mean of m projected p-values, NOT a calibrated p-value.
## No null calibration or reference allocations are generated here.

raptt_aggregate <- function(X, Y, k, m, projection = "haar") {
  n1 <- nrow(X)
  n2 <- nrow(Y)
  N <- n1 + n2
  n <- N - 2
  p <- ncol(X)
  kappa <- as.double(n1) * n2 / N
  stopifnot(n1 >= 2, n2 >= 2, ncol(Y) == p,
            k >= 1, k < min(n, p), k == floor(k),
            m >= 1, m == floor(m),
            all(is.finite(X)), all(is.finite(Y)))
  if (!projection %in% c("haar", "permuted_block"))
    stop("projection must be 'haar' or 'permuted_block'.")

  W <- rbind(X, Y)
  W_c <- sweep(W, 2, colMeans(W), "-")  # W_c = H_N W
  a_g0 <- c(rep(1 / n1, n1), rep(-1 / n2, n2))
  theta <- numeric(m)

  for (i in seq_len(m)) {
    R_i <- if (projection == "haar") raptt_projection_haar(p, k) else
      raptt_projection_permuted_block(p, k)
    QR <- qr(W_c %*% R_i, LAPACK = TRUE)
    diagonal <- abs(diag(qr.R(QR)))
    # LAPACK's rank field is not a numerical rank check.
    if (max(diagonal) == 0 ||
        min(diagonal) / max(diagonal) < 64 * .Machine$double.eps * N)
      stop("Centered projected data are numerically rank deficient.")
    Q_i <- qr.Q(QR)
    omega <- kappa * sum(crossprod(Q_i, a_g0)^2)
    
    # Guard against a singular or numerically near-singular
    # projected within-group covariance matrix.
    omega_tol <- 64 * .Machine$double.eps * N
    
    if (!is.finite(omega) || omega < 0 ||
        1 - omega <= omega_tol)
      stop("Numerical failure: omega outside [0,1) or too close to 1.")

    # T^2 = n*omega/(1-omega).
    x <- (n - k + 1) / k * omega / (1 - omega)
    theta[i] <- pf(x, df1 = k, df2 = n - k + 1, lower.tail = FALSE)
  }
  mean(theta)
}
