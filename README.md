# P-RAPTT: A Correction to RAPTT via Permutation Calibration

**Radhendushka Srivastava**  
Department of Mathematics, Indian Institute of Technology Bombay, India

## 1. Introduction

The RAndom Projection $T^2$-Test (RAPTT; Srivastava, Li and Ruppert, 2016) combines the p-values of Hotelling tests applied to randomly projected two-sample data. 
P-RAPTT retains this aggregate and replaces its calibration with a Monte Carlo permutation procedure. 
The correction establishes, by means of a counterexample with projected dimension $k=1$, that the null distribution
of the RAPTT aggregate can depend on the common population covariance matrix for every finite number $m\geq 2$ of
projections and in the limit as $m\to\infty$.

This repository provides annotated R functions for applying P-RAPTT to two observed data matrices. 
No estimate of the population covariance matrix or external RAPTT cutoff is required for the permutation calibration.

## 2. Statistical assumptions and data requirements

- The manuscript considers two independent Gaussian populations with a common positive-definite covariance matrix and tests equality of their means. Under the null hypothesis, the pooled observations are exchangeable. Permutation calibration is not automatically valid for paired samples, dependent observations, unequal null distributions or a general equality-of-means hypothesis without exchangeability.
- `X` and `Y` must be finite real numeric matrices of dimensions `n1 x p` and `n2 x p`, respectively. Rows represent observations and columns represent the same variables in the same order. Use at least two observations per group and at least two variables; missing and nonfinite values are not accepted.
- The implementation uses base/recommended R functions only. R 4.5.2 is the reference environment; check the numerical tests when using another R version or numerical library.
- The implementation includes numerical safeguards for rank-deficient centered projected data and quadratic forms outside [0,1) or numerically too close to 1.
Such cases cause an explicit error rather than an automatic regularization, clipping or resampling.

## 3. Getting started

Download or clone the repository, set the R working directory to the repository root, and execute:

```r
source("load_functions.R")
```

This loads the function definitions without running a simulation or installing packages. Each function has its own file under `R/`, with annotations explaining its mathematical role and, where applicable, its correspondence with manuscript equations, algorithms and sections.

For two observed matrices `X` and `Y` already available in R, a typical call is:

```r
# Illustrative settings: suitable for the dimension configuration below.
# For other dimensions, choose k, m and B in advance (see Section 5).
fit <- praptt_test(X, Y, k = 43L, m = 500L, B = 999L,
                   projection = "haar", alpha = 0.05)
fit$vartheta_B
fit$reject_PRAPTT
```

The result is the permutation-calibrated p-value and the rejection decision. The function does not require a reference covariance or a RAPTT cutoff.

## 4. Illustrative example: testing under the null and alternative

The two illustrations use the first dimension configuration in the manuscript: $p=200$, $n_1=n_2=50$ and $k=43$. We use the common covariance $\Sigma_3$ in Section 7.1, with diagonal entries 1 and adjacent off-diagonal entries 0.4. The smaller computational counts $m=500$ and $B=999$ are chosen for illustration.

### 4.1 Common settings and data generation

Run the following three code blocks in order, from the repository root. By default, the example uses R's current random-number state; results can vary between executions. A seed may optionally be set once at the beginning if reproducible draws are desired.

```r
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
```

### 4.2 Example 1: equal population means (null hypothesis)

Here both samples have population mean zero: $H_0:\mu_1=\mu_2=\mathbf{0}$. Apply P-RAPTT to the observed pair `X` and `Y0`. The output includes the calibrated p-value and the decision at the chosen significance level.

```r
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
```

### 4.3 Example 2: unequal population means (alternative hypothesis)

For the second illustration, use a 25% support proportion (50 of the 200 coordinates) and Alternative 1 of Section 7.4. Select the support uniformly, generate the entries of $v$ on the support independently from $N(1,1)$, and set all other entries to zero. With $\mu_1=\mathbf{0}$, define

$$
\mu_2(\lambda)=\lambda\left(\frac{2}{v^\top\Sigma^{-1}v}\right)^{1/2}v,\qquad
\frac12\mu_2(\lambda)^\top\Sigma^{-1}\mu_2(\lambda)=\lambda^2.
$$

The default $\lambda=1$ gives the manuscript's Mahalanobis normalization. The support proportion controls sparsity, whereas $\lambda$ controls standardized separation. To illustrate a stronger alternative, one may choose `lambda <- 2` in the common settings before running either test; the half squared Mahalanobis distance is then 4 rather than 1.

Construct `Y1` by adding $\mu_2(\lambda)$ to each row of `Y0`. The pair (`X`, `Y0`) represents equal population means; the different pair (`X`, `Y1`) represents unequal population means. This reuses the underlying Gaussian draws so that the population mean shift is the only change to the data. The two calls to P-RAPTT draw their allocations and projections afresh, without resetting the random-number state; they need not use identical test randomization.

```r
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
```

### 4.4 Interpreting the two illustrations

Under the null, the rejection probability is controlled at the nominal level under the manuscript's assumptions (exact at attainable levels under its no-ties conditions). Under the alternative, rejection is desirable but not guaranteed. Increasing the separation generally makes detection easier, although an individual randomized test outcome need not be monotone in $\lambda$.

A rejection under the null or a non-rejection under the alternative is possible. The two examples share the underlying Gaussian observations and are not independent simulation repetitions. Neither individual decision is an estimate of size or power; those quantities require repeated independent experiments. Choose the settings before testing, rather than adjusting them to obtain a desired p-value or decision.

The complete example, [`examples/example_two_samples.R`](examples/example_two_samples.R), prints the results of the two tests separately and records `sessionInfo()`. For actual data, use the observed matrices `X` and `Y` directly and call `praptt_test()` once with settings chosen before testing. The covariance matrix `Sigma` is used only to construct the illustrative populations; it is not an argument to `praptt_test()`.

## 5. Choice of test parameters

| Argument | Meaning | Illustrative setting | Requirement or interpretation |
| --- | --- | --- | --- |
| `k` | Projected dimension | 43 | Integer satisfying `1 <= k < min(p, n1+n2-2)`; use `k >= 2` for the manuscript's no-ties/exact-rank result under its stated assumptions |
| `m` | Number of independent random projections | 500 | Positive integer |
| `B` | Number of distinct reference allocations | 999 | Positive integer smaller than the effective allocation count |
| `projection` | Projection mechanism | `"haar"` | Either `"haar"` or `"permuted_block"` |
| `alpha` | Nominal significance level | 0.05 | Strictly between 0 and 1 |

Following RAPTT, Section 7.1 of the manuscript chooses the projected dimension $k$ by minimizing
$F^{-1}_{k,n-k+1}(0.95)$ over the admissible integers, where $n=n_1+n_2-2$.

The example uses smaller values of `m` and `B` than the manuscript's simulation study (`m=5000`, `B=4999`) to reduce computational cost. These settings are illustrative, not a universal tuning rule. The larger manuscript counts can be used by changing `m` and `B` in the example. Fix all settings before the test; do not choose them by minimizing the resulting p-value. If reproducible random draws are desired, optionally use `set.seed()` once before running the example in a compatible numerical environment.

P-RAPTT samples `B` distinct effective reference allocations without replacement, excluding the observed allocation. In the balanced case, complementary allocations have identical scores, so representatives containing pooled observation 1 are retained. The same realized collection of `m` projections is used for all `B+1` allocation scores. Near exhaustion of the effective allocation space, the current rejection-sampling routine can be slow.

The permuted-block construction can contain singleton blocks when $p < 2k$. In this case, the continuity condition in the definition of a RAPTT-admissible projection need not hold. The finite-sample permutation calibration nevertheless follows from the full-column-rank extension in Remark 5 of the manuscript.

## 6. Interpretation of the results

For pooled observations $W=(X^\top,Y^\top)^\top$, let $N=n_1+n_2$, $H_N=I_N-\mathbf{1}_N\mathbf{1}_N^\top/N$ and $W_c=H_NW$. The QR-based implementation forms $W_c$ by subtracting the pooled column means, without explicitly constructing $H_N$.

The observed aggregate is the average of the projected Hotelling p-values. It is a statistic, not itself a calibrated p-value. The Monte Carlo permutation rank and p-value are defined by equation (10) of the manuscript:


```math
\rho=1+\sum_{b=1}^{B}\mathbf{1}
\left\{
\bar{\theta}^{\ast}_{m,g_b}
\leq
\bar{\theta}^{\ast}_{m,g_0}
\right\},
\qquad
\vartheta_B=\frac{\rho}{B+1}.
```

P-RAPTT rejects the null hypothesis when $\vartheta_B\leq\alpha$. The weak comparison includes ties, ensuring the conservative rank convention. Under the manuscript's no-ties conditions, the rank is exactly discrete-uniform and the attainable rejection probability is $\lfloor(B+1)\alpha\rfloor/(B+1)$. The smallest possible p-value is $1/(B+1)$; for example, `B=999` permits the nominal level 0.05 under those conditions. Choose $B$ so that $\alpha(B+1)\geq1$ if rejection is to be possible.

| Returned field | Interpretation |
| --- | --- |
| `theta_bar_m_g0` | Observed average of projected p-values |
| `theta_bar_m` | Observed score followed by the `B` reference scores |
| `rho` | Permutation rank with weak comparisons |
| `vartheta_B` | P-RAPTT permutation-calibrated p-value |
| `reject_PRAPTT` | Logical rejection decision |
| `ties_g0` | Number of reference scores exactly equal to the observed score in floating-point arithmetic |
| `n1`, `n2`, `p`, `k`, `m`, `B`, `projection`, `alpha` | Test settings |

## 7. Function documentation

The main interface for applying P-RAPTT is `praptt_test()`.

| File under `R/` | Purpose | Manuscript reference |
| --- | --- | --- |
| `raptt_projection_haar.R` | Haar projection | Section 7.1 |
| `raptt_projection_permuted_block.R` | Permuted-block projection | Section 7.1 |
| `sample_allocations.R` | Distinct effective allocations | Equations (8)–(9) |
| `allocation_contrasts.R` | Matrix of allocation contrasts | Equation (14), Algorithm 1 |
| `praptt_aggregates.R` | QR-based computation of all allocation aggregates | Equations (4), (22)–(25), Algorithm 1 |
| `praptt_test.R` | P-RAPTT rank, p-value and rejection decision | Equation (10), Algorithm 1 |
| `check_test_data.R`, `check_test_settings.R` | Input validation | Implementation safeguards |

The repository also retains `raptt_aggregate()`, `raptt_cutoff()`, `raptt_calibrate()`, `raptt_test()` and `praptt_one_run()` as reference routines for numerical verification of the implementation. They are not required for applying P-RAPTT. 

For RAPTT calibration, the optional `Sigma_ref` argument defaults to the identity matrix. Unlike the pooled calibration in Section 7.2 of the manuscript, `raptt_calibrate()` uses a single reference covariance matrix. The identity default is a computational convention, not a covariance-invariance assertion: a reference-model cutoff does not guarantee nominal size for an arbitrary unknown population covariance. We recommend P-RAPTT under the assumptions of the manuscript.

## 8. Example and implementation verification

From the repository root, run in R:

```r
source("examples/example_two_samples.R")
source("tests/check_functions.R")
```

Alternatively, from a terminal:

```sh
Rscript --vanilla examples/example_two_samples.R
Rscript --vanilla tests/check_functions.R
```

The verification script checks projection orthonormality,
balanced and unbalanced allocation handling, agreement of
the QR calculation with direct projected Hotelling statistics,
consistency of the test interfaces, reference cutoffs,
selected invalid inputs and additional numerical edge cases.

These are numerical implementation checks, not the manuscript's size or power study. 
Record the output of `sessionInfo()` when checking the implementation; floating-point scores can differ slightly across numerical libraries.

## 9. Citation and reproducibility

Please cite Radhendushka Srivastava, *P-RAPTT: A Correction to RAPTT via Permutation Calibration*, when using this implementation. The method builds on the RAPTT procedure of Srivastava, Li and Ruppert (2016).

Srivastava, R., Li, P., and Ruppert, D. (2016).
RAPTT: An Exact Two-Sample Test in High Dimensions
Using Random Projections.
*Journal of Computational and Graphical Statistics*,
**25**(3), 954–970.
[DOI: 10.1080/10618600.2015.1062771](https://doi.org/10.1080/10618600.2015.1062771)

The code and computational results for reproducing the manuscript's simulation studies are maintained separately and can be made available for reproducibility checks.

## 10. License

The software in this repository is distributed under the [MIT License](LICENSE).
