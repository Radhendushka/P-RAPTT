## [I5] RAPTT calibration under a single Gaussian reference covariance.
## Unlike the simulation study in manuscript Section 7.2,
## this routine does not pool scores across covariance settings.
## n1, n2, p specify the dimensions of the two observed samples.
## Sigma_ref: optional p by p positive-definite reference covariance.
## If omitted (or NULL), use I_p; no covariance is estimated from the data.
## Under the chosen Gaussian reference null, simulate independent data
## pairs and independent projections, retaining the observed aggregates.
## The covariance-invariance correction means that these cutoffs need not
## control size under a different or unknown covariance matrix.
raptt_calibrate <- function(n1, n2, p, k, m, Ncal,
                            projection = "haar", alpha = 0.05,
                            Sigma_ref = NULL) {
  ## [I5a] Validate the dimensions before constructing the reference model.
  check_test_settings(n1, n2, p, k, m, projection, alpha)
  if (is.null(Sigma_ref)) {
    Sigma_ref <- diag(p)
    message("Using identity reference covariance; nominal size is not guaranteed for other covariances.")
  }
  if (!is.matrix(Sigma_ref) || !is.numeric(Sigma_ref) || is.complex(Sigma_ref) ||
      any(!is.finite(Sigma_ref)) || nrow(Sigma_ref) != p || ncol(Sigma_ref) != p ||
      !isSymmetric(unname(Sigma_ref)))
    stop("Sigma_ref must be a finite, real, symmetric p by p covariance matrix.")
  if (!is.numeric(Ncal) || is.complex(Ncal) || length(Ncal) != 1L ||
      !is.finite(Ncal) || Ncal < 1 || Ncal != floor(Ncal) ||
      Ncal > .Machine$integer.max)
    stop("Ncal must be a positive integer scalar.")
  if (Ncal*alpha < 10) warning("Few scores in the lower-tail calibration region; increase Ncal for inference.")
  L <- chol(Sigma_ref)  # t(L) %*% L = Sigma_ref; stops if not positive definite.
  ## [I5b] Simulate independent null datasets and calculate RAPTT scores.
  null_scores <- numeric(Ncal)
  N <- n1+n2
  for (j in seq_len(Ncal)) {
    W <- matrix(rnorm(N*p), N, p) %*% L
    X0 <- W[seq_len(n1), , drop = FALSE]
    Y0 <- W[n1+seq_len(n2), , drop = FALSE]
    null_scores[j] <- raptt_aggregate(X0, Y0, k, m, projection)
  }
  ## [I5c] Store the cutoff and all settings needed to interpret it.
  list(method = "RAPTT Gaussian reference calibration",
       n1 = n1, n2 = n2, p = p, k = k, m = m, Ncal = Ncal,
       projection = projection, alpha = alpha, Sigma = Sigma_ref,
       null_scores = null_scores, u_alpha = raptt_cutoff(null_scores, alpha))
}
