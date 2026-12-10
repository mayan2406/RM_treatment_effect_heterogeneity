# =============================================================================
# core/runner.R                                                OWNER: ASMITA
#
# run_mc()        repeats the whole experiment R times and stacks the results
# check_pieces()  after the merge: do everyone's functions fit together?
# =============================================================================

# one repetition: new customers -> every design -> every proxy -> every method
one_rep <- function(rep, designs, scenarios, proxies, noise_vars,
                    N, p1_variants, median_check, seed0) {
  out <- list()
  for (design in designs) for (scenario in scenarios) {
    seed <- seed0 + rep                              # same for all designs
    data <- simulate(design, scenario, N, seed)
    set.seed(seed + 10000000)                        # fresh luck for split and ML

    split <- if ("ml" %in% proxies) make_split(data, design)

    for (proxy in proxies) for (nv in if (proxy == "noisy") noise_vars else 0) {
      rows <- if (proxy == "ml") split               # fixed score: all rows (NULL)
      dat  <- add_proxy(data, proxy, scenario, split = rows, noise_var = nv)
      res  <- rbind(estimate_P1(dat, rows, p1_variants),
                    estimate_P0(dat, rows),
                    estimate_DiM(if (is.null(rows)) dat else dat[rows, ]))
      if (median_check && proxy == "ml") res <- rbind(res, estimate_P1_med(data, design))
      out[[length(out) + 1]] <-
        tibble::tibble(rep, design, scenario, proxy, noise_var = nv, res)
    }
  }
  do.call(rbind, out)
}

# R = repetitions. n_cores > 1 uses several cores (works on Windows too).
run_mc <- function(R, designs = c("be", "sbr_q"), scenarios = "s0",
                   proxies = "fixed", noise_vars = 0, N = 5000,
                   p1_variants = "p1", median_check = FALSE,
                   seed0 = 20261210, n_cores = 1) {
  args <- list(designs, scenarios, proxies, noise_vars, N, p1_variants,
               median_check, seed0)
  # one failed repetition must not destroy a long run: note it and go on
  safe <- function(rep, args) {
    tryCatch(suppressMessages(do.call(one_rep, c(list(rep), args))),
             error = function(e) paste0("repetition ", rep, ": ", conditionMessage(e)))
  }
  if (n_cores == 1) {
    res <- lapply(seq_len(R), safe, args = args)
  } else {
    environment(safe) <- globalenv()
    cl <- parallel::makeCluster(n_cores)
    on.exit(parallel::stopCluster(cl))
    parallel::clusterCall(cl, function(folder) {
      setwd(folder)
      suppressPackageStartupMessages(library(GenericML))
      for (f in list.files("core", pattern = "[.]R$", full.names = TRUE)) source(f)
    }, getwd())
    res <- parallel::parLapplyLB(cl, seq_len(R), safe, args = args)
  }
  failed <- vapply(res, is.character, logical(1))
  if (all(failed)) stop("Every repetition failed. First error: ", res[[1]])
  if (any(failed)) warning(sum(failed), " of ", R, " repetitions failed. First: ",
                           res[failed][[1]])
  tibble::as_tibble(data.table::rbindlist(res[!failed]))
}

# -----------------------------------------------------------------------------
# Run this every time you copy in somebody's file. Prints OK or who to ask.
# -----------------------------------------------------------------------------
check_pieces <- function(designs = c("be", "cr", "sbr_q")) {
  ok <- TRUE
  report <- function(what, owner, expr) {
    msg <- tryCatch(expr, error = function(e) conditionMessage(e))
    if (is.null(msg)) { cat("OK      ", what, "\n"); return(invisible()) }
    ok <<- FALSE
    cat("PROBLEM ", what, "-> ask", owner, ":", msg, "\n")
  }
  missing_cols <- function(x, need) {
    m <- setdiff(need, names(x))
    if (length(m)) paste("missing columns:", paste(m, collapse = ", "))
  }
  in_cols  <- c("y", "d", paste0("z", 1:20), "stratum", "p", "tau")
  out_cols <- c("method", "param", "estimate", "se", "ci_low", "ci_high",
                "reject", "truth")
  for (ds in designs) report(paste0("simulate(\"", ds, "\")"), "Mayan",
    missing_cols(simulate(ds, "s0", 2000, 1), in_cols))
  report("same customers in every design", "Mayan", {
    a <- simulate(designs[1], "s0", 2000, 1); b <- simulate(designs[2], "s0", 2000, 1)
    if (!identical(a$z1, b$z1)) "customers differ although the seed is the same"
  })
  dat <- tryCatch(add_proxy(simulate("sbr_q", "s0", 2000, 1), "fixed", "s0"),
                  error = function(e) { cat("PROBLEM  add_proxy:", conditionMessage(e), "\n")
                                        ok <<- FALSE; NULL })
  if (!is.null(dat)) {
    report("estimate_P1",  "Asmita", missing_cols(estimate_P1(dat),  out_cols))
    report("estimate_P0",  "Lukas",  missing_cols(estimate_P0(dat),  out_cols))
    report("estimate_DiM", "Lukas",  missing_cols(estimate_DiM(dat), out_cols))
  }
  report("perf", "Lukas", { x <- perf(run_mc(3, N = 2000)); NULL })
  cat(if (ok) "\nEverything fits together.\n" else "\nFix the PROBLEM lines first.\n")
  invisible(ok)
}
