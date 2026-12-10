# core/estimate_DiM.R
# DiM, the difference in means: reference estimator for the ATE beta1.
# Same formulas as estimators() in Lab 2, Section 3.2.
# Code sprint, 10 Dec 2026 (Part B, Lukas).

library(dplyr)

#' DiM: difference in means between treated and control units
#'
#' In ML runs, call it with data[split, ], so that all methods of a replication
#' use the same units.
#'
#' @param data data with columns y (outcome) and d (0/1).
#' @return tibble with 1 row: method = "dim", param = "beta1", estimate, se,
#'   ci_low, ci_high, reject, truth (= NA; filled in by the runner).
estimate_DiM <- function(data) {
  # Input checks: stop with a clear message instead of returning silently wrong numbers.
  if (!all(c("y", "d") %in% names(data))) stop("estimate_DiM: columns y and d are required")
  if (!is.numeric(data$y)) stop("estimate_DiM: y must be numeric (not factor or character)")
  if (!(is.numeric(data$d) || is.logical(data$d))) stop("estimate_DiM: d must be numeric 0/1 or logical")
  if (anyNA(data$y) || anyNA(data$d)) stop("estimate_DiM: missing values in y or d")
  if (!all(data$d %in% c(0, 1))) stop("estimate_DiM: d must be 0 or 1")
  if (sum(data$d == 1) < 2 || sum(data$d == 0) < 2) {
    stop("estimate_DiM: fewer than 2 treated or control units")
  }

  Y <- data$y; D <- data$d                                    # names as in Lab 2
  est <- mean(Y[D == 1]) - mean(Y[D == 0])                    # difference in means
  se  <- sqrt(var(Y[D == 1]) / sum(D) + var(Y[D == 0]) / sum(1 - D))
  # With n1 = n p treated units, se^2 = V_cr / n, the variance estimator of the notes (Lab 2, Section 1).

  tibble(
    method   = "dim",
    param    = "beta1",
    estimate = est,
    se       = se,
    ci_low   = est - 1.96 * se,                               # 95 % interval
    ci_high  = est + 1.96 * se,
    reject   = abs(est / se) > 1.96,                          # two-sided 5 % test of H0: beta1 = 0
    truth    = NA_real_                                       # filled in by the runner
  )
}
