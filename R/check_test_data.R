## [I2] Validate the two data matrices for the public test interfaces.
## No automatic imputation, centering by group, scaling or data selection.
check_test_data <- function(X, Y) {
  if (!is.matrix(X) || !is.matrix(Y) || !is.numeric(X) || !is.numeric(Y) ||
      is.complex(X) || is.complex(Y) || any(!is.finite(X)) || any(!is.finite(Y)))
    stop("X and Y must be finite real numeric matrices.")
  if (nrow(X) < 2L || nrow(Y) < 2L || ncol(X) != ncol(Y) || ncol(X) < 2L)
    stop("Use at least two observations per group and the same >=2 variables.")
  if (!is.null(colnames(X)) && !is.null(colnames(Y)) &&
      !identical(colnames(X), colnames(Y)))
    stop("X and Y must have identical column names and order when both are named.")
  invisible(TRUE)
}
