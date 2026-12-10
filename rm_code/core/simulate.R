
library(tidyverse)
 
# ---- 0. Parameters

dgp <- list()
dgp$lambda    <- 0.75    # heterogeneity strength (notation sheet); sd(tau) = lambda/sqrt(12)
dgp$beta1     <- 0.3     # ATE in every scenario (notation sheet)
dgp$n_strata  <- 10      # G for the decile designs (notation sheet: deciles of q)
dgp$fine_size <- 4       # n_s for SBR-fine (notation sheet: strata of 4)
 
dgp$a_step <- dgp$lambda / sqrt(12)
 
dgp$b0 <-  4
dgp$b1 <- -4
dgp$b2 <-  0.5
dgp$b3 <-  0.5
 
dgp$sigma_eps <- 1.5
 
# PROVISIONAL: the 4 noise levels are fixed after the ML test run in week 51
# (notation sheet). Until then these are placeholders.
dgp$noise_var_levels <- c(0, 1/48, 1/24, 1/16)
 
dgp$designs   <- c("be", "cr", "sbr_q", "sbr_fine", "sbr_q_het", "be_het")
dgp$scenarios <- c("s0", "s1", "s2", "s3")
 
# ---- 1. The customers (Lab 1, Layer 1)
 
tau_fun <- function(z1, z2, scenario) {
  switch(scenario,
         s0 = rep(dgp$beta1, length(z1)),                    # same effect for everyone
         s1 = dgp$beta1 + dgp$lambda * (z1 - 0.5),               # riskier customers respond more
         s2 = dgp$beta1 + dgp$lambda * (z2 - 0.5),               # only tenure matters
         s3 = dgp$beta1 + dgp$a_step * if_else(z1 > 0.5, 1, -1), # step where p jumps
         stop("unknown scenario: ", scenario))           # D12: typo -> error
}
 
# true_values(): call it ONCE per scenario x noise_var and reuse the value for
# all replications of that cell. method = "numerical" simulates 1e6 customers
# and takes a few seconds per call, so never call it once per replication.
# The proxy noise here is NORMAL with variance noise_var:
#   S = z1 + rnorm(n, sd = sqrt(noise_var)).
# add_proxy() in the runner must build S exactly the same way, otherwise the
# numerical S3 value does not match the runs.
true_values <- function(scenario, noise_var = 0,
                        method = if (scenario == "s3") "numerical" else "exact") {
  if (method == "exact") {
    beta2 <- switch(scenario,
                    s0 = 0,
                    s1 = dgp$lambda / (1 + 12 * noise_var),
                    s2 = 0,
                    stop("no exact formula for ", scenario, "; use method = \"numerical\""))
  } else {
    beta2 <- with_local_seed(dgp$seed_ref, {
      ref <- gen_data(dgp$n_ref, scenario)
      S   <- ref$z1 + rnorm(dgp$n_ref, sd = sqrt(noise_var))
      cov(ref$tau, S) / var(S)
    })
  }
  list(beta1 = dgp$beta1, beta2 = beta2)
}
 
dgp$n_ref    <- 1e6
dgp$seed_ref <- 20261210   # the date of the code sprint
 
with_local_seed <- function(seed, expr) {
  old <- if (exists(".Random.seed", envir = globalenv())) get(".Random.seed", envir = globalenv())
  on.exit(if (is.null(old)) rm(".Random.seed", envir = globalenv())
          else assign(".Random.seed", old, envir = globalenv()))
  set.seed(seed)
  expr                  # evaluated only here, after set.seed (R evaluates lazily)
}
 
mu0_fun <- function(z1, z2, z3) {
  dgp$b0 + dgp$b1 * z1 + dgp$b2 * z2 + dgp$b3 * z3
}
 
gen_data <- function(N, scenario) {
  z <- matrix(runif(N * 20), ncol = 20)          # N x 20 independent U(0,1) draws
  colnames(z) <- paste0("z", 1:20)               # names z1, ..., z20
  as_tibble(z) %>%                               # q = z1, t = z2 (no extra columns)
    mutate(
      tau = tau_fun(z1, z2, scenario),
      eps = rnorm(N, sd = dgp$sigma_eps),            # D2
      y0  = mu0_fun(z1, z2, z3) + eps,           # revenue without the campaign
      y1  = y0 + tau                             # D3: same eps, so y1 - y0 = tau
    ) %>%
    select(-eps)                                 # D3: eps dropped
}
 
# ---- 2. The designs (Lab 1 Layers 2 and 3)
 
reveal_y <- function(dat) dat %>% mutate(y = if_else(d == 1, y1, y0))
 
p_of_stratum <- function(stratum, p_het) if_else(stratum <= 5, p_het[1], p_het[2])
 
treat_exactly <- function(n_s, p_s) {
  k <- n_s * p_s
  stopifnot(abs(k - round(k)) < 1e-8)
  as.integer(sample(n_s) <= round(k))
}
 
assign_be <- function(dat, p_het) {
  dat %>%
    mutate(stratum = ntile(z1, dgp$n_strata),        # D4, D6
           p       = 0.5,                        # D7
           d       = rbinom(n(), size = 1, prob = p)) %>%
    add_count(stratum, name = "n_s") %>%         # n_s = rows per stratum
    reveal_y()
}
 
assign_cr <- function(dat, p_het) {
  dat %>%
    mutate(stratum = ntile(z1, dgp$n_strata),        # D4, D6
           p       = 0.5,
           d       = treat_exactly(n(), 0.5)) %>%
    add_count(stratum, name = "n_s") %>%
    reveal_y()
}
 
assign_sbr_q <- function(dat, p_het) {
  dat %>%
    mutate(stratum = ntile(z1, dgp$n_strata), p = 0.5) %>%
    group_by(stratum) %>%
    mutate(n_s = n(), d = treat_exactly(n(), 0.5)) %>%
    ungroup() %>%
    reveal_y()
}
 
assign_sbr_fine <- function(dat, p_het) {
  stopifnot(nrow(dat) %% dgp$fine_size == 0)
  dat %>%
    mutate(stratum = ceiling(rank(z1) / dgp$fine_size), p = 0.5) %>%
    group_by(stratum) %>%
    mutate(n_s = n(), d = treat_exactly(n(), 0.5)) %>%
    ungroup() %>%
    reveal_y()
}
 
assign_sbr_q_het <- function(dat, p_het) {
  dat %>%
    mutate(stratum = ntile(z1, dgp$n_strata),
           p       = p_of_stratum(stratum, p_het)) %>%
    group_by(stratum) %>%
    mutate(n_s = n(), d = treat_exactly(n(), p[1])) %>%   # p is constant within a stratum
    ungroup() %>%
    reveal_y()
}
 
assign_be_het <- function(dat, p_het) {
  dat %>%
    mutate(stratum = ntile(z1, dgp$n_strata),
           p       = p_of_stratum(stratum, p_het),       # D7: design probability
           d       = rbinom(n(), size = 1, prob = p)) %>%
    add_count(stratum, name = "n_s") %>%
    reveal_y()
}
 
assign_design <- function(dat, design, p_het = c(0.3, 0.6)) {
  f <- switch(design,
              be        = assign_be,
              cr        = assign_cr,
              sbr_q     = assign_sbr_q,
              sbr_fine  = assign_sbr_fine,
              sbr_q_het = assign_sbr_q_het,
              be_het    = assign_be_het,
              stop("unknown design: ", design))  # D12
  f(dat, p_het)
}
 
# ---- 3. The wrapper
simulate <- function(design, scenario, N, seed, p_het = c(0.3, 0.6)) {
  if (design != "sbr_fine") stopifnot(N %% dgp$n_strata == 0)   # equal deciles (D4)
  set.seed(seed)
  gen_data(N, scenario) %>%
    assign_design(design, p_het) %>%
    select(num_range("z", 1:20), tau, y0, y1, stratum, n_s, p, d, y)
}
 