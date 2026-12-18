## [I4] Inverse empirical CDF cutoff, manuscript Section 7.2.
## Input: a vector of independently generated null scores.
## The result is the ceil(alpha*Ncal)-th ordered score (quantile type 1).
## It is an estimated reference-model cutoff, not a universal RAPTT cutoff.
raptt_cutoff <- function(null_scores, alpha = 0.05) {
  if (!is.numeric(null_scores) || is.complex(null_scores) ||
      !is.null(dim(null_scores)) || !length(null_scores) ||
      any(!is.finite(null_scores)) || any(null_scores < 0 | null_scores > 1))
    stop("null_scores must be a nonempty numeric vector in [0,1].")
  if (!is.numeric(alpha) || is.complex(alpha) || length(alpha) != 1L ||
      !is.finite(alpha) || alpha <= 0 || alpha >= 1)
    stop("alpha must be strictly between 0 and 1.")
  as.numeric(quantile(null_scores, probs = alpha, type = 1, names = FALSE))
}
