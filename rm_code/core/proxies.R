# =============================================================================
# core/proxies.R                                               OWNER: ASMITA
#
# Adds the guess "who benefits most?" (the proxy S) to the data, so that P0 and
# P1 both use exactly the same S.
#
# add_proxy(data, proxy, scenario, split, noise_var)  ->  data plus the columns
#   proxy     S
#   baseline  B (only with proxy = "ml"; the fixed score has no B)
#   beta1     true ATE
#   beta2     true BLP slope for this S
# =============================================================================

N_TREES <- 100          # trees per forest. 500 is about 4x slower. DECIDE (all)
LEARNER <- sprintf("mlr3::lrn('ranger', num.trees = %d, num.threads = 1)", N_TREES)

add_proxy <- function(data, proxy, scenario, split = NULL, noise_var = 0) {

  if (proxy == "fixed") {                     # S = q
    data$proxy <- data$z1

  } else if (proxy == "noisy") {              # S = q + noise (Part B check)
    data$proxy <- data$z1 + rnorm(nrow(data), sd = sqrt(noise_var)) # TODO Lukas

  } else if (proxy == "ml") {                 # S and B from a random forest
    Z   <- as.matrix(data[, paste0("z", 1:20)])
    aux <- setdiff(seq_len(nrow(data)), split)           # learn on this half only
    B <- proxy_BCA(Z, data$d, data$y, A_set = aux, learner = LEARNER)$estimates
    S <- proxy_CATE(Z, data$d, data$y, A_set = aux, learner = LEARNER,
                    proxy_BCA = B)$estimates$CATE        # treated minus control fit
    data$baseline <- B
    data$proxy    <- S

  } else stop("unknown proxy: ", proxy)

  # the truth, needed for bias and coverage
  data$beta1 <- 0.3
  data$beta2 <- if (proxy == "ml") {
    cov(data$tau[split], data$proxy[split]) / var(data$proxy[split])
  } else switch(scenario,
    s0 = 0,
    s1 = 0.75 * (1 / 12) / (1 / 12 + noise_var),         # 0.75 without noise
    s2 = 0,
    NA)                                                  # s3: TODO Mayan
  data
}
