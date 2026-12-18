## P-RAPTT: A Correction to RAPTT via Permutation Calibration
## Radhendushka Srivastava | Department of Mathematics, IIT Bombay
## [A2] Effective allocation space and sampling without replacement:
## manuscript Section 3, equations (8)-(9).
## Input: group sizes n1,n2 and number B of reference allocations.
## Output: n1-by-(B+1) integer matrix g. Column 1 is g0; other columns
## are distinct, uniformly sampled effective allocations excluding g0.
## For equal group sizes, retain only representatives containing row 1
## to remove the complement duplication. The hash table rejects repeats.
## B must be strictly smaller than the effective allocation count G.
## Rejection sampling becomes inefficient if B is close to G.

sample_allocations <- function(n1, n2, B) {
  N <- n1 + n2
  G <- choose(N, n1) / (if (n1 == n2) 2 else 1)
  stopifnot(n1 >= 2, n2 >= 2, n1 == floor(n1), n2 == floor(n2),
            length(B) == 1L, is.finite(B), B >= 1, B == floor(B), B < G)
  g <- matrix(0L, nrow = n1, ncol = B + 1L)
  g[, 1L] <- seq_len(n1)
  seen <- new.env(hash = TRUE, parent = emptyenv())
  # Use a short prefix as the hash-table key and retain
  # the complete allocation string for exact duplicate checking.
  key0 <- paste(g[, 1L], collapse = ",")
  assign(substr(key0, 1L, 1000L), key0, envir = seen)
  
  b <- 2L
  
  while (b <= B + 1L) {
    
    candidate <- if (n1 == n2) {
      c(1L, sort(1L + sample.int(N - 1L, n1 - 1L)))
    } else sort(sample.int(N, n1))
    
    key <- paste(candidate, collapse = ",")
    
    bucket_id <- substr(key, 1L, 1000L)
    
    bucket <- get0(bucket_id, envir = seen,
                   inherits = FALSE,
                   ifnotfound = character(0L))
    
    if (!(key %in% bucket)) {
      g[, b] <- candidate
      assign(bucket_id, c(bucket, key), envir = seen)
      b <- b + 1L
    }
  }
  g
}
