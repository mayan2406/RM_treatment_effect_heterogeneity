# tests/test_estimate_P0.R
# Minimal test: estimate_P0() (demeaned) against lm() with real strata dummies
# and sandwich. Checks all 5 variants, once with all rows (strata of 4) and
# once with split (main half = pairs). Tolerance 1e-6, as in the freeze test.
# Run from the project folder: testthat::test_file("tests/test_estimate_P0.R")

library(testthat)
library(sandwich)

# Find the project folder: test_file() starts in tests/, Rscript in the project folder.
root <- if (dir.exists("core")) "." else ".."
source(file.path(root, "core", "estimate_P0.R"))

# Small test data: 200 units, strata of 4 neighbours in z1, 2 treated in each.
# Heteroskedastic errors, so that the HC variants really differ.
make_test_data <- function(n = 200, seed = 20261210) {
  set.seed(seed)
  z1 <- sort(runif(n))                                     # sorted by risk
  stratum <- rep(seq_len(n / 4), each = 4)                  # 4 neighbours per stratum
  d <- as.vector(replicate(n / 4, sample(c(1, 1, 0, 0))))  # 2 treated per stratum
  proxy <- z1 + rnorm(n, 0, 0.3)                            # noisy proxy
  y <- 1 - z1 + d * (0.3 + 0.75 * (z1 - 0.5)) + rnorm(n, 0, 0.5 + d)
  data.frame(y = y, d = d, proxy = proxy, stratum = stratum, z1 = z1)
}

# Reference: lm with real dummies and sandwich, variants as in the notation sheet.
reference_P0 <- function(df) {
  df$sc <- df$proxy - mean(df$proxy)
  fit <- lm(y ~ factor(stratum) + proxy + d + d:sc, data = df)
  V <- list(
    p0_hc0 = vcovHC(fit, type = "HC0"),
    p0_hc1 = vcovHC(fit, type = "HC1"),
    p0_hc2 = vcovHC(fit, type = "HC2"),
    p0_cl  = vcovCL(fit, cluster = ~stratum, type = "HC0", cadjust = TRUE),
    p0_hc3 = vcovHC(fit, type = "HC3")
  )
  data.frame(method   = names(V),
             estimate = unname(coef(fit)["d:sc"]),
             se       = sapply(V, function(v) sqrt(v["d:sc", "d:sc"])))
}

# Print the maximum deviation per variant (estimate and standard error).
compare <- function(ours, ref, label) {
  m <- merge(ours, ref, by = "method", suffixes = c("_ours", "_lm"))
  out <- data.frame(
    method      = m$method,
    max_dev_est = abs(m$estimate_ours - m$estimate_lm),
    max_dev_se  = abs(m$se_ours - m$se_lm)
  )
  cat("\n", label, "\n", sep = "")
  print(out, digits = 3, row.names = FALSE)
  out
}

df <- make_test_data()

test_that("all rows (strata of 4): demeaned = lm with dummies", {
  ours <- estimate_P0(df)
  dev  <- compare(ours, reference_P0(df), "Strata of 4, all 200 rows")
  expect_lt(max(dev$max_dev_est), 1e-6)
  expect_lt(max(dev$max_dev_se), 1e-6)
})

test_that("with split (pairs: 1 treated + 1 control per stratum)", {
  # Main half as in the design: per stratum the first treated and the first control unit.
  split <- unlist(lapply(split(seq_len(nrow(df)), df$stratum), function(idx) {
    c(idx[df$d[idx] == 1][1], idx[df$d[idx] == 0][1])
  }))
  ours <- estimate_P0(df, split = split)
  dev  <- compare(ours, reference_P0(df[split, ]), "Pairs, 100 rows (split)")
  expect_lt(max(dev$max_dev_est), 1e-6)
  expect_lt(max(dev$max_dev_se), 1e-6)
})

test_that("output format as agreed", {
  out <- estimate_P0(df)
  expect_identical(names(out), c("method", "param", "estimate", "se",
                                 "ci_low", "ci_high", "reject", "truth"))
  expect_identical(out$method, c("p0_hc0", "p0_hc1", "p0_hc2", "p0_cl", "p0_hc3"))
  expect_true(all(out$param == "beta2"))
  expect_true(all(is.na(out$truth)))
  expect_type(out$reject, "logical")
})

test_that("clear errors instead of silently wrong numbers", {
  # Missing column.
  expect_error(estimate_P0(df[, c("y", "d", "stratum")]), "missing columns: proxy")
  # y or proxy as factor would otherwise be replaced by level codes.
  df_f <- df; df_f$y <- factor(round(df_f$y, 1))
  expect_error(estimate_P0(df_f), "must be numeric")
  df_f <- df; df_f$proxy <- factor(round(df_f$proxy, 2))
  expect_error(estimate_P0(df_f), "must be numeric")
  # Bad split: duplicates, decimals, logical, negative, out of range.
  expect_error(estimate_P0(df, split = c(1, 1, 2, 3)), "duplicate")
  expect_error(estimate_P0(df, split = c(1.7, 2.7)), "whole row numbers")
  expect_error(estimate_P0(df, split = rep(c(TRUE, FALSE), 100)), "whole row numbers")
  expect_error(estimate_P0(df, split = -(1:100)), "outside")
  expect_error(estimate_P0(df, split = c(1:99, 999)), "outside")
  # Split with only treated units in each stratum (not stratified by arm).
  expect_error(estimate_P0(df, split = which(df$d == 1)), "only treated or only control")
  # Split that does not match the row order (pairs broken up).
  set.seed(3)
  expect_error(estimate_P0(df, split = sort(sample(200, 100))), "only one unit|only treated")
})

test_that("d as logical gives the same result as d as 0/1", {
  df_l <- df; df_l$d <- df_l$d == 1
  expect_equal(estimate_P0(df_l), estimate_P0(df))
})

# Slow check in the real Part B setting (fixed score, N = 5,000, 1,250 dummies; lm takes about 1 min).
# Run before the code freeze with: Sys.setenv(RUN_SLOW_TESTS = "true")
test_that("real setting: fixed score, N = 5,000, all 5 variants equal lm with dummies", {
  skip_if_not(Sys.getenv("RUN_SLOW_TESTS") == "true", "slow test; set RUN_SLOW_TESTS=true to run")
  source(file.path(root, "core", "simulate.R"))
  dat <- simulate("sbr_fine", "s1", 5000, seed = 7)
  dat$proxy <- dat$z1
  dev <- compare(estimate_P0(dat), reference_P0(as.data.frame(dat)), "Fixed score, N = 5,000")
  expect_lt(max(dev$max_dev_est), 1e-6)
  expect_lt(max(dev$max_dev_se), 1e-6)
})
