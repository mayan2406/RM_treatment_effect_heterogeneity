# core/perf.R
# Performance measures with their Monte Carlo standard errors (MCSE),
# built like perf() in Lab 2 (Section 1) and the summary step of Lab 1 (Section 6).
# Code sprint, 10 Dec 2026 (Part B, Lukas).

library(dplyr)

# Input checks: stop with a clear message instead of returning silently wrong numbers.
check_results <- function(results) {
  needed <- c("design", "scenario", "proxy", "noise_var", "method", "param", "rep",
              "estimate", "se", "ci_low", "ci_high", "reject", "truth")
  missing_cols <- setdiff(needed, names(results))
  if (length(missing_cols) > 0) stop("perf: missing columns: ", paste(missing_cols, collapse = ", "))

  # Without the truth, bias and coverage are meaningless.
  if (anyNA(results$truth)) {
    stop("perf: truth is missing in ", sum(is.na(results$truth)), " rows. ",
         "The runner must fill truth from true_values() before calling perf().")
  }
  # Numbers must be numeric, reject must be TRUE/FALSE (the text "TRUE" would give NA).
  for (v in c("estimate", "se", "ci_low", "ci_high", "truth", "noise_var")) {
    if (!(is.numeric(results[[v]]) || all(is.na(results[[v]])))) stop("perf: column ", v, " must be numeric")
  }
  if (!is.logical(results$reject)) stop("perf: column reject must be logical (TRUE/FALSE)")
  # A failed estimate must not disappear into an average.
  if (anyNA(results$estimate) || anyNA(results$ci_low) || anyNA(results$ci_high) || anyNA(results$reject)) {
    stop("perf: missing values in estimate, ci_low, ci_high or reject")
  }
  # se may be NA only for a whole method (p1_med, p1_med_pkg), never for single replications.
  se_na <- results %>% group_by(method) %>% summarise(part = any(is.na(se)) && !all(is.na(se)), .groups = "drop")
  if (any(se_na$part)) {
    stop("perf: se is missing in some but not all replications of: ",
         paste(se_na$method[se_na$part], collapse = ", "))
  }
  # Each replication only once per method and parameter; duplicates would shrink every MCSE.
  keys <- c("design", "scenario", "proxy", "noise_var", "method", "param", "rep")
  if (anyDuplicated(results[keys]) > 0) {
    stop("perf: duplicated replications (same design, scenario, proxy, noise_var, method, param and rep); ",
         "were results bound together twice?")
  }
  # Within one cell, all methods must use the same replications.
  rep_sets <- results %>%
    group_by(design, scenario, proxy, noise_var, method, param) %>%
    summarise(reps = paste(sort(unique(rep)), collapse = ","), .groups = "drop") %>%
    group_by(design, scenario, proxy, noise_var) %>%
    summarise(same = n_distinct(reps) == 1, .groups = "drop")
  if (!all(rep_sets$same)) {
    stop("perf: within a design x scenario x proxy x noise_var cell, methods have different replications; ",
         "did an estimator fail in some replications?")
  }
  # noise_var values that differ only by rounding (1/48 vs 0.0208333) would split one level into two.
  nv <- sort(unique(results$noise_var[!is.na(results$noise_var)]))
  if (length(nv) > 1 && any(diff(nv) < 1e-6)) {
    stop("perf: noise_var values differ only by rounding (", paste(signif(nv, 8), collapse = ", "),
         "); use the values from noise_var_levels everywhere")
  }
  invisible(TRUE)
}

#' perf: bias, MC-SD, SE/SD, rejection rate, coverage and CI length, each with its MCSE
#'
#' @param results one row per replication x method x parameter: the output of
#'   estimate_*() plus the columns design, scenario, proxy, noise_var and rep added
#'   by the runner, with truth filled in.
#' @return one row per design x scenario x proxy x noise_var x method x param.
perf <- function(results) {
  check_results(results)

  results %>%
    mutate(err = estimate - truth) %>%                              # error of each replication
    group_by(design, scenario, proxy, noise_var, method, param) %>%
    summarise(
      R              = length(estimate),                            # replications, as in Lab 2
      bias           = mean(err),                                   # Lab 1: mean(estimate) - theta_0
      bias_mcse      = sd(err) / sqrt(R),                           # Lab 1: sd(estimate) / sqrt(n())
      mc_sd          = sd(err),                                     # spread around the truth
      mc_sd_mcse     = sd((err - mean(err))^2 / (2 * mc_sd)) / sqrt(R),
      se_sd          = mean(se) / mc_sd,                            # 1 = the SE has the right size
      se_sd_mcse     = sd(se / mc_sd - mean(se) * (err - mean(err))^2 / (2 * mc_sd^3)) / sqrt(R),
      rej_rate       = mean(reject),                                # Lab 2: reject
      rej_rate_mcse  = sqrt(rej_rate * (1 - rej_rate) / R),         # Lab 2: reject_mcse
      coverage       = mean(ci_low <= truth & truth <= ci_high),    # Lab 2: coverage
      coverage_mcse  = sqrt(coverage * (1 - coverage) / R),         # Lab 2: coverage_mcse
      ci_length      = mean(ci_high - ci_low),
      ci_length_mcse = sd(ci_high - ci_low) / sqrt(R),
      n_rep          = R,
      .groups = "drop"
    ) %>%
    select(-R)

  # Notes on the formulas:
  # - mc_sd_mcse and se_sd_mcse use the delta method: each replication's effect on the
  #   SD (and on mean(se) / SD) is averaged like in bias_mcse. For normal errors,
  #   mc_sd_mcse is close to the textbook value mc_sd / sqrt(2 (R - 1)).
  # - coverage uses ci_low and ci_high instead of Lab 2's abs(est - theta_0) <= 1.96 * se,
  #   because p1_med (Part A) has its own interval and se = NA. For Wald intervals both agree.
}
