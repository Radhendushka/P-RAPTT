## P-RAPTT: Illustrative high-dimensional two-sample tests
## Radhendushka Srivastava
## Department of Mathematics, IIT Bombay
## Run from the repository root.
## No fixed seed is imposed; R uses its current random-number state.

## [E1] Load the statistical functions.
source("load_functions.R")

## Optional: set a seed once to reproduce the random draws.
## set.seed(123)

## [E2] Common settings (manuscript Sections 7.1 and 7.4).
p  <- 200L
n1 <- 50L
n2 <- 50L
k  <- 43L

## Choose all settings before running either test.
m <- 500L
B <- 999L
alpha <- 0.05
projection <- "haar"
support_pct <- 25L
lambda <- 1  # manuscript normalization; 2 gives a stronger alternative
stopifnot(is.finite(lambda), lambda > 0)

## For the manuscript's full computational counts, use:
## m <- 5000L
## B <- 4999L

## [E3] Common covariance Sigma_3 and independent Gaussian samples.
Sigma <- diag(p)
Sigma[cbind(1:(p-1), 2:p)] <- 0.4
Sigma[cbind(2:p, 1:(p-1))] <- 0.4
L <- chol(Sigma)  # t(L) %*% L = Sigma
X <- matrix(rnorm(n1*p), n1, p) %*% L
Y0 <- matrix(rnorm(n2*p), n2, p) %*% L

## [E4] Example 1: Data generated under H0 (mu1 = mu2 = 0).
## Algorithm 1 and equation (10) of the manuscript.
cat("\n===== Example 1: Equal population means (H0) =====\n")

fit_null <- praptt_test(
  X = X, Y = Y0, k = k, m = m, B = B,
  projection = projection, alpha = alpha
)

## Report the null illustration separately.
cat("Support proportion: 0%\n")
cat("Half squared Mahalanobis distance: 0\n")
cat("Significance level:", alpha, "\n")
cat("Observed aggregate:", fit_null$theta_bar_m_g0, "\n")
cat("Permutation rank:", fit_null$rho, "\n")
cat("P-RAPTT p-value:", fit_null$vartheta_B, "\n")
cat("Decision:", if (fit_null$reject_PRAPTT) "Reject H0" else "Do not reject H0", "\n")
cat("Numerical ties:", fit_null$ties_g0, "\n")

## [E5] Example 2: Data generated under H1 (mu1 = 0, mu2 != 0).
## Alternative 1, manuscript Section 7.4.
cat("\n===== Example 2: Unequal population means (H1) =====\n")

## Select a 25% support uniformly and generate its entries from N(1, 1).
support_size <- as.integer(p * support_pct / 100)
support <- sort(sample.int(p, support_size))
v <- numeric(p)
v[support] <- rnorm(support_size, mean = 1, sd = 1)

## Normalize using v^T Sigma^{-1} v = ||(L^T)^{-1} v||^2.
## No explicit inverse of Sigma is required.
mahal <- sum(forwardsolve(t(L), v)^2)
mu2 <- lambda * sqrt(2 / mahal) * v

## Verify the half squared Mahalanobis distance.
constraint <- sum(forwardsolve(t(L), mu2)^2) / 2
stopifnot(abs(constraint - lambda^2) < 1e-10)

## Reuse the Gaussian draws, but shift the mean of the second sample.
## (X, Y0) is the null example; (X, Y1) is the alternative example.
Y1 <- sweep(Y0, 2, mu2, "+")

## A new call draws reference allocations and projections afresh.
fit_alternative <- praptt_test(
  X = X, Y = Y1, k = k, m = m, B = B,
  projection = projection, alpha = alpha
)

## Report the alternative illustration separately.
cat("Support proportion:", paste0(support_pct, "%"), "\n")
cat("Half squared Mahalanobis distance:", constraint, "\n")
cat("Significance level:", alpha, "\n")
cat("Observed aggregate:", fit_alternative$theta_bar_m_g0, "\n")
cat("Permutation rank:", fit_alternative$rho, "\n")
cat("P-RAPTT p-value:", fit_alternative$vartheta_B, "\n")
cat("Decision:", if (fit_alternative$reject_PRAPTT) "Reject H0" else "Do not reject H0", "\n")
cat("Numerical ties:", fit_alternative$ties_g0, "\n")

## [E6] Interpretation.
## The examples share Gaussian draws, not necessarily the test randomization.
## Sigma is used only to generate the illustrative data, not in either test.
## A rejection under H0 and a non-rejection under H1 are both possible.
## These are two illustrations, not estimates of empirical size or power.
## Choose lambda before testing, not by inspecting the p-values.

## [E7] Record the computational environment.
print(sessionInfo())
