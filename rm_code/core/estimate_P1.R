# =============================================================================
# core/estimate_P1.R                                           OWNER: ASMITA
#
# P1 = the BLP test of Chernozhukov et al. (2025, eq. 3.1), run by GenericML.
#
# estimate_P1(data, split)        P1, one regression
# estimate_P1_med(data, design)   Part A check: median over 10 splits
#
# Both return one row per method x parameter (beta1, beta2):
#   method, param, estimate, se, ci_low, ci_high, reject, truth
# =============================================================================

HC1 <- setup_vcov(arguments = list(type = "HC1"))

# variants: "p1", and for Part A also "p1_no_b" (without B) and
#           "p1_no_ctrl" (without any controls)
estimate_P1 <- function(data, split = NULL, variants = "p1") {
  if (!is.null(split)) data <- data[split, ]        # ML: main half. Fixed: all rows
  S     <- data$proxy
  has_B <- !is.null(data$baseline)                  # FALSE with the fixed score
  B     <- if (has_B) data$baseline else numeric(nrow(data))

  # without B in the first place, "p1_no_b" would just repeat "p1"
  if (!has_B) variants <- setdiff(variants, "p1_no_b")

  rows <- lapply(variants, function(v) {
    # controls X1: 1, B, S -- and p, p*S when p differs across strata (Part C)
    funs <- "S"
    if (has_B && v == "p1")       funs <- c("B", funs)
    p_varies <- length(unique(data$p)) > 1
    if (p_varies)                 funs <- c(funs, "p")
    pS <- if (p_varies) cbind(pS = data$p * S) else NULL
    X1 <- if (v == "p1_no_ctrl") setup_X1(funs_Z = NULL)
          else setup_X1(funs_Z = funs, covariates = pS)

    fit <- BLP(Y = data$y, D = data$d, propensity_scores = data$p,
               proxy_BCA = B, proxy_CATE = S,
               X1_control = X1, vcov_control = HC1)
    g  <- fit$generic_targets[c("beta.1", "beta.2"), ]
    b  <- unname(g[, "Estimate"])
    se <- unname(g[, "Std. Error"])
    tibble::tibble(method = v, param = c("beta1", "beta2"),
                   estimate = b, se = se,
                   ci_low = b - 1.96 * se, ci_high = b + 1.96 * se,
                   reject = abs(b / se) > 1.96,
                   truth = c(data$beta1[1], data$beta2[1]))
  })
  do.call(rbind, rows)
}

# -----------------------------------------------------------------------------
# Part A, split check: GenericML makes 10 splits itself and we take medians.
#   p1_med      medians of estimate and 95% interval, reject = p_bar <= 0.05
#   p1_med_pkg  the stricter package version: p-value doubled once more,
#               interval at level 1 - 2*alpha = 95% with alpha = 0.025
# -----------------------------------------------------------------------------
estimate_P1_med <- function(data, design, num_splits = 10) {
  strat <- if (design %in% c("be", "cr", "be_het")) setup_stratify() else
    setup_stratify(indt = data[, c("stratum", "d")],
                   group = c("stratum", "d"), size = 0.5)
  x <- GenericML(Z = as.matrix(data[, paste0("z", 1:20)]), D = data$d, Y = data$y,
                 learners_GenericML = LEARNER, learner_propensity_score = data$p,
                 num_splits = num_splits, stratify = strat,
                 X1_BLP = setup_X1(funs_Z = c("B", "S")), vcov_BLP = HC1,
                 Z_CLAN = data.matrix(data["z1"]),        # CLAN: not used
                 significance_level = 0.025, seed = sample.int(1e8, 1))

  per_split <- x$generic_targets[[1]]$BLP           # parameter x number x split
  pkg       <- get_BLP(x, plot = FALSE)
  rows <- lapply(1:2, function(j) {
    est_s <- per_split[j, "Estimate", ]             # one number per split
    se_s  <- per_split[j, "Std. Error", ]
    p_bar <- 2 * min(median(per_split[j, "Pr(<z)", ]), median(per_split[j, "Pr(>z)", ]))
    p_pkg <- min(1, 2 * pkg$p_value[[j]])
    # beta2 differs by split. Known only if tau is constant (S0); else NA. TODO
    truth <- if (j == 1) 0.3 else if (var(data$tau) < 1e-12) 0 else NA_real_
    tibble::tibble(method = c("p1_med", "p1_med_pkg"), param = paste0("beta", j),
      estimate = c(median(est_s), pkg$estimate[[j]]), se = NA_real_,
      ci_low  = c(median(est_s - 1.96 * se_s), pkg$confidence_interval[j, "lower"]),
      ci_high = c(median(est_s + 1.96 * se_s), pkg$confidence_interval[j, "upper"]),
      reject  = c(p_bar <= 0.05, p_pkg <= 0.05),
      truth   = truth)
  })
  do.call(rbind, rows)
}
