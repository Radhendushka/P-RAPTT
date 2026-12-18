## [I1] Input validation for public interfaces (not a simulation function).
## Check the dimension restriction used by the aggregate routines.
check_test_settings <- function(n1, n2, p, k, m, projection, alpha) {
  integers <- list(n1 = n1, n2 = n2, p = p, k = k, m = m)
  ok <- vapply(integers, function(z) {
    is.numeric(z) && !is.complex(z) && length(z) == 1L &&
      is.finite(z) && z == floor(z) && z <= .Machine$integer.max
  }, logical(1))
  if (!all(ok)) stop("n1, n2, p, k and m must be finite integer scalars.")
  if (n1 < 2 || n2 < 2 || p < 2 || k < 1 || k >= min(p, n1+n2-2) || m < 1)
    stop("Require n1,n2 >= 2, p >= 2, 1 <= k < min(p,n1+n2-2), and m >= 1.")
  if (!is.character(projection) || length(projection) != 1L ||
      is.na(projection) || !projection %in% c("haar", "permuted_block"))
    stop("projection must be 'haar' or 'permuted_block'.")
  if (!is.numeric(alpha) || is.complex(alpha) || length(alpha) != 1L ||
      !is.finite(alpha) || alpha <= 0 || alpha >= 1)
    stop("alpha must be a finite scalar strictly between 0 and 1.")
  invisible(TRUE)
}
