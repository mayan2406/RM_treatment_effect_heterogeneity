# core/estimate_P0.R
# P0, the common practice: OLS of Y on strata dummies, S, D and D * (S - S_bar)
# (notation sheet, Section 4; Bugni, Canay and Shaikh 2018, Section 4.2).
#
# Instead of 1,250 dummies we subtract the stratum mean from every variable, the
# "within transformation" of Stock and Watson (2008, eq. 2). By Frisch-Waugh-Lovell,
# the regression on the demeaned variables gives the same coefficients and the same
# residuals as the regression with dummies. Its standard errors, however, are not
# automatically those of the dummy regression (Bugni et al. 2018, Remark 4.7), so we
# correct them below: HC1 counts the dummies, HC2 and HC3 add 1/n_s to the leverage.
# tests/test_estimate_P0.R checks every variant against lm() with real dummies.
# Code sprint, 10 Dec 2026 (Part B, Lukas).

library(dplyr)
library(sandwich)

# Input checks: stop with a clear message instead of returning silently wrong numbers.
check_P0_input <- function(data, split) {
  missing_cols <- setdiff(c("y", "d", "proxy", "stratum"), names(data))
  if (length(missing_cols) > 0) {
    stop("estimate_P0: missing columns: ", paste(missing_cols, collapse = ", "))
  }
  if (!is.null(split)) {
    if (!is.numeric(split) || anyNA(split) || any(split != round(split))) {
      stop("estimate_P0: split must be a vector of whole row numbers (not logical, not decimals)")
    }
    if (any(split < 1) || any(split > nrow(data))) {
      stop("estimate_P0: split contains row numbers outside 1..nrow(data)")
    }
    if (anyDuplicated(split) > 0) stop("estimate_P0: split contains duplicate row numbers")
    data <- data[split, ]
  }
  # A factor would be turned into its level codes without any warning.
  if (!is.numeric(data$y) || !is.numeric(data$proxy)) {
    stop("estimate_P0: y and proxy must be numeric (not factor or character)")
  }
  if (!(is.numeric(data$d) || is.logical(data$d))) stop("estimate_P0: d must be numeric 0/1 or logical")
  if (anyNA(data$y) || anyNA(data$d) || anyNA(data$proxy) || anyNA(data$stratum)) {
    stop("estimate_P0: missing values in y, d, proxy or stratum")
  }
  if (!all(data$d %in% c(0, 1))) stop("estimate_P0: d must be 0 or 1")

  strata <- data %>%
    group_by(stratum) %>%
    summarise(n_s = n(), n_treated = sum(d), .groups = "drop")
  if (nrow(strata) < 2) stop("estimate_P0: at least 2 strata are needed")
  if (any(strata$n_s < 2)) {
    stop("estimate_P0: a stratum has only one unit in the sample; ",
         "is split computed on the same data, in the same row order?")
  }
  if (any(strata$n_treated == 0 | strata$n_treated == strata$n_s)) {
    stop("estimate_P0: a stratum has only treated or only control units; ",
         "check split (it must be stratified by stratum x arm) and the assignment")
  }
  invisible(TRUE)
}

#' P0: OLS with strata dummies, five standard-error variants for beta2
#'
#' @param data  data after simulate() and add_proxy(), with columns y, d (0/1),
#'   proxy (S) and stratum.
#' @param split row numbers of the main half (format of GenericML's M_set);
#'   NULL = all rows (fixed score).
#' @return tibble with 5 rows (p0_hc0, p0_hc1, p0_hc2, p0_cl, p0_hc3), param = "beta2",
#'   columns method, param, estimate, se, ci_low, ci_high, reject, truth (= NA; the
#'   runner fills it in, since the analysis only sees observed data, Lab 1, Section 2).
estimate_P0 <- function(data, split = NULL) {
  check_P0_input(data, split)
  if (!is.null(split)) data <- data[split, ]              # main half only (ML runs)

  # Within transformation: subtract the stratum mean from every variable.
  dat <- data %>%
    mutate(DS = d * (proxy - mean(proxy))) %>%            # D (S - S_bar), S_bar = mean of S in this sample
    group_by(stratum) %>%
    mutate(
      n_s  = n(),                                         # units in the stratum (4, or 2 in pairs)
      Y_t  = y - mean(y),                                 # demeaned outcome
      S_t  = proxy - mean(proxy),                         # demeaned proxy
      D_t  = d - mean(d),                                 # demeaned treatment
      DS_t = DS - mean(DS)                                # demeaned interaction
    ) %>%
    ungroup()

  # OLS without intercept: the stratum means (dummies) are already removed.
  fit <- lm(Y_t ~ 0 + S_t + D_t + DS_t, data = dat)
  if (anyNA(coef(fit))) stop("estimate_P0: regressors collinear after demeaning")
  beta2 <- unname(coef(fit)["DS_t"])                      # same coefficient as with dummies

  n <- nrow(dat)                                          # observations in the regression
  G <- n_distinct(dat$stratum)                            # number of strata (or pairs)
  k <- G + 3                                              # parameters of the dummy regression: G dummies + S, D, D(S - S_bar)
  u <- residuals(fit)                                     # same residuals as with dummies
  h <- 1 / dat$n_s + hatvalues(fit)                       # leverage in the dummy regression

  # Variance of beta2_hat in the five variants (notation sheet, Section 4).
  # vcovHC(fit, type = "HC1") would divide by n - 3 and forget the G dummies (Remark 4.7),
  # so HC1 is computed from HC0 by hand; HC2 and HC3 get the full leverage h via omega.
  V_hc0 <- vcovHC(fit, type = "HC0")["DS_t", "DS_t"]                     # u^2, no correction
  V_hc1 <- V_hc0 * n / (n - k)                                             # counts the dummies
  V_hc2 <- vcovHC(fit, omega = u^2 / (1 - h))["DS_t", "DS_t"]              # u^2 / (1 - h)
  V_hc3 <- vcovHC(fit, omega = u^2 / (1 - h)^2)["DS_t", "DS_t"]            # u^2 / (1 - h)^2
  V_cl  <- vcovCL(fit, cluster = dat$stratum, type = "HC0",
                  cadjust = TRUE)["DS_t", "DS_t"]                          # by stratum, times G / (G - 1)

  se <- sqrt(c(V_hc0, V_hc1, V_hc2, V_cl, V_hc3))

  tibble(
    method   = c("p0_hc0", "p0_hc1", "p0_hc2", "p0_cl", "p0_hc3"),
    param    = "beta2",
    estimate = beta2,
    se       = se,
    ci_low   = beta2 - 1.96 * se,                         # 95 % interval
    ci_high  = beta2 + 1.96 * se,
    reject   = abs(beta2 / se) > 1.96,                    # two-sided 5 % test of H0: beta2 = 0
    truth    = NA_real_                                   # filled in by the runner
  )
}
