# tests/test_true_values.R
# Checks true_values() from core/simulate.R (Mayan) against a large sample
# generated with the actual tau_fun(). Fails if the formula and the DGP code
# do not match (e.g. because tau_fun() is changed later).
# Run from the project folder: testthat::test_file("tests/test_true_values.R")
#
# Aligned with Mayan's core/simulate.R (10 Dec 2026):
#   - true_values(scenario, noise_var, method) returns list(beta1, beta2);
#     method = "exact" (S0–S2) or "numerical" (reference sample, default for S3).
#   - simulate(design, scenario, N, seed) returns the columns z1 and tau.
#   - The noisy proxy is S = z1 + e, e normal, Var(e) = noise_var (as in
#     true_values()). add_proxy() is not in simulate.R yet, so it is built by hand here.

library(testthat)
library(sandwich)

# Find the project folder: test_file() starts in tests/, Rscript in the project folder.
root <- if (dir.exists("core")) "." else ".."
source(file.path(root, "core", "simulate.R"))

lambda_test <- 0.75            # own name, so that lambda from simulate.R is not overwritten
N_ref       <- 2e5             # size of the test sample
seed_test   <- 1210            # own seed, only for this test (not seed_ref)
noise_test  <- c(0, 0.05, 0.5) # check points only, not the 4 noise levels of the study

# Numerical beta2 = cov(tau, S) / var(S) as an OLS slope, with a robust SE,
# so that the tolerance matches the size of the sampling error.
numeric_beta2 <- function(tau, proxy) {
  fit <- lm(tau ~ proxy)
  list(est = unname(coef(fit)[2]),
       se  = sqrt(vcovHC(fit, type = "HC0")[2, 2]))
}

# Exact value derived from tau_fun(): S1 is linear in z1, S0/S2 do not depend on z1.
exact_beta2 <- function(scenario, noise_var) {
  if (scenario == "s1") lambda_test / (1 + 12 * noise_var) else 0
}

# Tolerance: 4 standard errors; at least 1e-8, because in S1 without noise the
# slope must come out exact up to rounding (tau is then exactly linear in S).
tol <- function(se) max(4 * se, 1e-8)

test_that("true_values() has the agreed format", {
  tv <- true_values("s0", 0)
  expect_type(tv, "list")
  expect_named(tv, c("beta1", "beta2"), ignore.order = TRUE)
  expect_length(tv$beta1, 1)
  expect_length(tv$beta2, 1)
})

for (sc in c("s0", "s1", "s2")) {
  ref <- simulate("be", sc, N_ref, seed_test)  # design does not matter: only z1 and tau count

  test_that(paste("beta1 matches the sample,", sc), {
    tv <- true_values(sc, 0)
    expect_equal(tv$beta1, 0.3, tolerance = 1e-12)
    se_mean <- sd(ref$tau) / sqrt(N_ref)
    expect_lt(abs(mean(ref$tau) - tv$beta1), tol(se_mean))
  })

  for (v in noise_test) {
    test_that(paste0("beta2 matches formula and sample, ", sc, ", noise_var = ", v), {
      set.seed(seed_test + 1)
      proxy <- ref$z1 + rnorm(N_ref, 0, sqrt(v))
      num <- numeric_beta2(ref$tau, proxy)
      tv  <- true_values(sc, v)

      # 1. The function returns the exact value.
      expect_equal(tv$beta2, exact_beta2(sc, v), tolerance = 1e-12)
      # 2. The exact value agrees with the DGP code (numerically).
      expect_lt(abs(num$est - exact_beta2(sc, v)), tol(num$se))
    })
  }
}

test_that("noise_var = 0 gives the same as the fixed score", {
  expect_equal(true_values("s1", 0)$beta2, lambda_test, tolerance = 1e-12)
})

# ---- Extra tests for Mayan's numerical route (reference sample of dgp$n_ref units)

test_that("numerical route hits the exact value in S0–S2 (reference sample large enough)", {
  for (sc in c("s0", "s1", "s2")) {
    for (v in c(0, 0.05)) {   # own check points, independent of noise_var_levels
      num_tv <- true_values(sc, v, method = "numerical")$beta2
      # Tolerance: 4 SE of the slope at n_ref, scaled up from the test sample.
      ref <- simulate("be", sc, N_ref, seed_test)
      set.seed(seed_test + 2)
      se_ref <- numeric_beta2(ref$tau, ref$z1 + rnorm(N_ref, 0, sqrt(v)))$se * sqrt(N_ref / dgp$n_ref)
      expect_lt(abs(num_tv - exact_beta2(sc, v)), tol(se_ref),
                label = paste0("|numerical - exact|, ", sc, ", noise_var = ", v))
    }
  }
})

test_that("numerical route is reproducible and does not shift the shared random numbers", {
  set.seed(42); a <- runif(1)
  set.seed(42); invisible(true_values("s3", 0)); b <- runif(1)
  expect_identical(a, b)                                         # random stream unchanged
  expect_identical(true_values("s3", 0), true_values("s3", 0))   # same value on every call
})
