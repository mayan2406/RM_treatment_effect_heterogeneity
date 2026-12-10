# tests/test_integration.R
# Smoke test: do simulate(), estimate_P0(), estimate_DiM(), true_values() and perf()
# fit together? Checks formats and the design only, no results (that is the script's job).
# Run from the project folder: testthat::test_file("tests/test_integration.R")

library(testthat)

# Find the project folder: test_file() starts in tests/, Rscript in the project folder.
root <- if (dir.exists("core")) "." else ".."
for (f in c("simulate.R", "estimate_P0.R", "estimate_DiM.R", "perf.R")) {
  source(file.path(root, "core", f))
}

# One data set in the Part B design: SBR-fine, N = 5,000, fixed score as proxy.
dat <- simulate("sbr_fine", "s0", 5000, seed = 1)
dat$proxy <- dat$z1                                # fixed score: S = q = z1 (otherwise add_proxy())

test_that("SBR-fine: 1,250 strata of 4, exactly 2 treated in each", {
  expect_equal(length(unique(dat$stratum)), 1250)
  expect_true(all(dat$n_s == 4))
  expect_true(all(tapply(dat$d, dat$stratum, sum) == 2))
})

test_that("estimate_P0() and estimate_DiM() run on simulate() data", {
  p0  <- estimate_P0(dat)
  dim_out <- estimate_DiM(dat)
  expect_equal(nrow(p0), 5)
  expect_equal(nrow(dim_out), 1)
  expect_false(anyNA(p0$se))
})

test_that("main half (split): 1,250 pairs with 1 treated and 1 control each", {
  # Split within stratum × arm: from each stratum 1 treated and 1 control unit.
  set.seed(2)
  split <- unlist(lapply(split(seq_len(nrow(dat)), dat$stratum), function(idx) {
    c(sample(idx[dat$d[idx] == 1], 1), sample(idx[dat$d[idx] == 0], 1))
  }))
  expect_equal(length(split), 2500)
  p0 <- estimate_P0(dat, split = split)
  expect_equal(nrow(p0), 5)
  expect_false(anyNA(p0$se))
})

test_that("chain up to perf(): truth from true_values(), perf() gives one row per method", {
  tv <- true_values("s0", 0)
  res <- do.call(rbind, lapply(1:3, function(r) {
    d <- simulate("sbr_fine", "s0", 5000, seed = 100 + r)
    d$proxy <- d$z1
    out <- rbind(estimate_P0(d), estimate_DiM(d))
    out$truth <- ifelse(out$param == "beta1", tv$beta1, tv$beta2)   # the runner's job
    out$rep <- r
    out
  }))
  res$design <- "sbr_fine"; res$scenario <- "s0"; res$proxy <- "fixed"; res$noise_var <- 0
  out <- perf(res)
  expect_equal(nrow(out), 6)                       # 5 P0 variants + DiM
  expect_true(all(out$n_rep == 3))
})
