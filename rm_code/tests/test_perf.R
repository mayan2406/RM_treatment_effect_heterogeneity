# tests/test_perf.R
# Minimal test for estimate_DiM() and perf(): 500 replications under H0
# (no effect); the rejection rate of DiM must be close to 5 %.
# Run from the project folder: testthat::test_file("tests/test_perf.R")

library(testthat)
library(dplyr)

# Find the project folder: test_file() starts in tests/, Rscript in the project folder.
root <- if (dir.exists("core")) "." else ".."
source(file.path(root, "core", "estimate_DiM.R"))
source(file.path(root, "core", "perf.R"))

# One replication: 200 units, exactly 100 treated, no effect (H0 true).
one_rep <- function(r) {
  n <- 200
  d <- as.integer(sample(n) <= n / 2)            # complete randomization as in Lab 2
  y <- rnorm(n, mean = 1)                        # Y(1) = Y(0): effect 0
  estimate_DiM(data.frame(y = y, d = d)) %>%
    mutate(rep = r)                              # attach the replication number
}

# 500 replications with a fixed seed, then add the columns the runner normally sets.
set.seed(20261210)
res <- bind_rows(lapply(1:500, one_rep)) %>%
  mutate(design = "cr", scenario = "h0_test", proxy = "none", noise_var = NA_real_,
         truth = 0)                              # true effect in this test: 0

out <- perf(res)
print(as.data.frame(out), digits = 3)

test_that("rejection rate under H0 close to 5 % (within 3 MCSE)", {
  expect_lt(abs(out$rej_rate - 0.05), 3 * out$rej_rate_mcse)
})

test_that("coverage close to 95 % and SE/SD close to 1 (within 3 MCSE)", {
  expect_lt(abs(out$coverage - 0.95), 3 * out$coverage_mcse)
  expect_lt(abs(out$se_sd - 1), 3 * out$se_sd_mcse)
})

test_that("perf() computes bias and rejection rate as by hand", {
  expect_equal(out$bias, mean(res$estimate - res$truth))
  expect_equal(out$rej_rate, mean(res$reject))
  expect_equal(out$n_rep, 500L)
})

test_that("perf() returns exactly the agreed columns", {
  expect_identical(names(out), c("design", "scenario", "proxy", "noise_var", "method", "param",
                                 "bias", "bias_mcse", "mc_sd", "mc_sd_mcse", "se_sd", "se_sd_mcse",
                                 "rej_rate", "rej_rate_mcse", "coverage", "coverage_mcse",
                                 "ci_length", "ci_length_mcse", "n_rep"))
})

test_that("perf() stops if truth is missing", {
  res_bad <- res
  res_bad$truth[3] <- NA
  expect_error(perf(res_bad), "truth is missing")
})

test_that("perf() stops instead of returning silently wrong numbers", {
  # Results bound together twice: would double n_rep and shrink every MCSE.
  expect_error(perf(bind_rows(res, res)), "duplicated replications")
  # rep column missing: duplicates could not be detected.
  expect_error(perf(select(res, -rep)), "missing columns: rep")
  # A method missing in some replications: methods compared on different data.
  res2 <- bind_rows(res, mutate(res, method = "other"))
  expect_error(perf(filter(res2, !(method == "other" & rep <= 5))), "different replications")
  # reject stored as text: mean() would give NA.
  res_chr <- res; res_chr$reject <- as.character(res_chr$reject)
  expect_error(perf(res_chr), "must be logical")
  # A failed estimate (NA) must not vanish into an average.
  res_na <- res; res_na$estimate[7] <- NA
  expect_error(perf(res_na), "missing values in estimate")
  # se missing in single replications only.
  res_se <- res; res_se$se[7] <- NA
  expect_error(perf(res_se), "se is missing in some")
  # noise_var differing only by rounding would split one noise level into two groups.
  res_nv <- bind_rows(mutate(res, noise_var = 1/48),
                      mutate(res, noise_var = 0.0208333, scenario = "other"))
  expect_error(perf(res_nv), "differ only by rounding")
})

test_that("se = NA for a whole method (as for p1_med) is allowed", {
  res_med <- mutate(res, se = NA_real_)
  out_med <- perf(res_med)
  expect_true(is.na(out_med$se_sd))
  expect_false(is.na(out_med$rej_rate))
})
