## P-RAPTT: A Correction to RAPTT via Permutation Calibration
## Radhendushka Srivastava | Department of Mathematics, IIT Bombay
## [A3] Allocation contrast matrix A, manuscript equation (14)
## and Algorithm 1. Input: allocation matrix g and sample sizes.
## Column b equals a_g: +1/n1 on the first group's row indices and
## -1/n2 elsewhere. Every column sums to zero. The checks ensure the
## observed allocation is first and all effective allocations are valid.
## Output: (n1+n2)-by-(B+1) matrix A.

allocation_contrasts <- function(g, n1, n2) {
  N <- n1 + n2
  stopifnot(is.matrix(g), nrow(g) == n1, ncol(g) >= 2L,
            all(is.finite(g)), all(g == floor(g)), all(g >= 1 & g <= N),
            all(g[, 1L] == seq_len(n1)))
  if (!all(apply(g, 2, function(x) all(diff(x) > 0))))
    stop("Each allocation must contain sorted, distinct row indices.")
  if (n1 == n2 && any(g[1L, ] != 1L)) stop("Invalid balanced representative.")
  if (anyDuplicated(apply(g, 2, paste, collapse = ",")))
    stop("Repeated effective allocation (including g0).")
  A <- matrix(-1/n2, nrow = N, ncol = ncol(g))
  A[cbind(as.vector(g), rep(seq_len(ncol(g)), each = n1))] <- 1/n1
  A
}
