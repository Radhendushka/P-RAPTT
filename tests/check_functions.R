## Lightweight public-interface regression checks (base R only).
## Run from repository root: Rscript --vanilla tests/check_functions.R
source("load_functions.R")
tol <- 1e-10
near <- function(a, b) isTRUE(all.equal(a, b, tolerance = tol, check.attributes = FALSE))
expect_error <- function(expr) stopifnot(inherits(try(force(expr), silent = TRUE), "try-error"))

## [T1] Both projection mechanisms give orthonormal columns.
for (project in list(raptt_projection_haar, raptt_projection_permuted_block)) {
  set.seed(1)
  R <- project(12, 3)
  stopifnot(identical(dim(R), c(12L, 3L)), near(crossprod(R), diag(3)))
}

## [T2] Balanced and unbalanced allocations; observed column first.
for (n2 in c(6L, 7L)) {
  n1 <- 6L; p <- 12L; k <- 3L; m <- 4L; B <- 19L
  set.seed(2)
  X <- matrix(rnorm(n1*p), n1, p)
  Y <- matrix(rnorm(n2*p), n2, p)
  g <- sample_allocations(n1, n2, B)
  A <- allocation_contrasts(g, n1, n2)
  stopifnot(identical(as.integer(g[, 1L]), seq_len(n1)),
            !anyDuplicated(apply(g, 2, paste, collapse = ",")),
            near(colSums(A), rep(0, B+1)))
  if (n1 == n2) stopifnot(all(g[1L, ] == 1L))
  for (projection in c("haar", "permuted_block")) {
    ## [T3] QR implementation versus direct projected Hotelling calculations.
    set.seed(3)
    fast <- praptt_aggregates(X, Y, k, m, projection, g)
    set.seed(3)
    W <- rbind(X, Y); N <- n1+n2; n <- N-2L; kappa <- n1*n2/N
    direct <- numeric(B+1L)
    for (i in seq_len(m)) {
      R <- if (projection == "haar") raptt_projection_haar(p,k) else raptt_projection_permuted_block(p,k)
      Z <- W %*% R
      for (b in seq_len(B+1L)) {
        Z1 <- Z[g[, b], , drop = FALSE]
        Z2 <- Z[-g[, b], , drop = FALSE]
        delta <- colMeans(Z1)-colMeans(Z2)
        S <- ((n1-1)*cov(Z1)+(n2-1)*cov(Z2))/n
        T2 <- kappa*sum(delta*solve(S, delta))
        direct[b] <- direct[b]+pf((n-k+1)/(n*k)*T2,k,n-k+1,lower.tail=FALSE)
      }
    }
    stopifnot(near(fast, direct/m))
    ## [T4] Same projections imply the same observed RAPTT aggregate.
    set.seed(3)
    stopifnot(near(fast[1L], raptt_aggregate(X,Y,k,m,projection)))
    ## [T5] Public P-RAPTT wrapper versus unchanged paired routine.
    set.seed(4)
    fit <- praptt_test(X,Y,k,m,B,projection)
    set.seed(4)
    paired <- praptt_one_run(X,Y,k,m,B,projection,u_alpha=0.2)
    stopifnot(near(fit$theta_bar_m, paired$theta_bar_m),
              identical(fit$rho, paired$rho),
              identical(fit$reject_PRAPTT, paired$reject_PRAPTT),
              fit$rho == 1L+sum(fit$theta_bar_m[-1L] <= fit$theta_bar_m_g0),
              fit$ties_g0 == sum(fit$theta_bar_m[-1L] == fit$theta_bar_m_g0),
              fit$vartheta_B == fit$rho/(B+1L))
  }
}

## [T6] Type-1 cutoff and new reference-calibration interface.
stopifnot(raptt_cutoff(c(0.1,0.4,0.2,0.3),alpha=0.5) == 0.2)
set.seed(5)
cal <- suppressMessages(suppressWarnings(raptt_calibrate(nrow(X),nrow(Y),ncol(X),
                                     k=3,m=2,Ncal=5)))
stopifnot(identical(cal$Sigma, diag(ncol(X))),
          cal$u_alpha == raptt_cutoff(cal$null_scores,cal$alpha))
## [T6a] Omitted, NULL and explicitly specified identity give identical results.
set.seed(5)
cal_null <- suppressMessages(suppressWarnings(raptt_calibrate(nrow(X),nrow(Y),ncol(X),
                                     k=3,m=2,Ncal=5,Sigma_ref=NULL)))
set.seed(5)
cal_identity <- suppressWarnings(raptt_calibrate(nrow(X),nrow(Y),ncol(X),
                                     k=3,m=2,Ncal=5,Sigma_ref=diag(ncol(X))))
stopifnot(identical(cal, cal_null), identical(cal, cal_identity))
## [T6b] A user-defined covariance is retained and used in the null generator.
Sigma_ref <- toeplitz(0.4^(0:(ncol(X)-1L)))
set.seed(5)
cal_custom <- suppressWarnings(raptt_calibrate(nrow(X),nrow(Y),ncol(X),
                                     k=3,m=2,Ncal=5,Sigma_ref=Sigma_ref))
stopifnot(identical(cal_custom$Sigma, Sigma_ref))
set.seed(5)
W_ref <- matrix(rnorm((nrow(X)+nrow(Y))*ncol(X)), nrow(X)+nrow(Y), ncol(X)) %*% chol(Sigma_ref)
score_ref <- raptt_aggregate(W_ref[seq_len(nrow(X)),,drop=FALSE],
                            W_ref[nrow(X)+seq_len(nrow(Y)),,drop=FALSE],
                            k=3,m=2,projection="haar")
stopifnot(near(score_ref, cal_custom$null_scores[1L]),
          cal_custom$u_alpha == raptt_cutoff(cal_custom$null_scores,cal_custom$alpha))
set.seed(6)
fit <- raptt_test(X,Y,cal)
set.seed(6)
stopifnot(near(fit$theta_bar_m_g0,raptt_aggregate(X,Y,cal$k,cal$m,cal$projection)),
          identical(fit$reject_RAPTT,fit$theta_bar_m_g0 < cal$u_alpha))

## [T7] Selected invalid inputs must stop rather than produce a decision.
expect_error(raptt_calibrate(nrow(X),nrow(Y),ncol(X),k=3,m=2,Ncal=5,Sigma_ref=diag(2)))
expect_error(suppressWarnings(raptt_calibrate(nrow(X),nrow(Y),ncol(X),k=3,m=2,Ncal=5,
                                      Sigma_ref=matrix(0,ncol(X),ncol(X)))))
expect_error(praptt_test(X,Y,k=ncol(X),m=2,B=19))
expect_error(praptt_test(X,Y,k=3,m=2,B=0))
expect_error(sample_allocations(2,2,3))
expect_error(raptt_test(X[-1L,,drop=FALSE],Y,cal))
expect_error(praptt_test(matrix(0,6,12),matrix(0,7,12),k=3,m=2,B=19))

## [T8] Additional numerical edge cases.

## Exactly singular within-group covariance.
Xsing <- matrix(rep(c(0.5, -1.2), each = 3L), 3L, 2L)
Ysing <- matrix(rep(c(1.7, 2.4), each = 3L), 3L, 2L)

set.seed(3)
expect_error(
  praptt_test(Xsing, Ysing, k = 1L, m = 1L,
              B = 1L, alpha = 0.5)
)

## Reference sampling with large allocation keys.
set.seed(7)
g_large <- sample_allocations(3000L, 3000L, 2L)

stopifnot(
  identical(dim(g_large), c(3000L, 3L)),
  all(g_large[1L, ] == 1L),
  !anyDuplicated(apply(g_large, 2, paste, collapse = ","))
)

cat("PASS: All numerical implementation checks (T1-T8).\n")
print(sessionInfo())
