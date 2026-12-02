# simulation_check.R
# Known-answer check of the estimation step.
# Simulate analytic data where current smokers have a known 8-point higher
# prevalence than never smokers, then check that diff_with_se() recovers it.
# This checks estimation and bootstrap SEs only (not loading or cleaning).

#' Simulate one analytic data set with a known gap
#'
#' @param n_strata Number of strata (2 PSUs each).
#' @param per_psu Adults per PSU.
#' @param p Prevalence for Never, Former, Current.
#' @return Data frame with smoke, y, strata, psu, w.
simulate_analytic <- function(n_strata = 40, per_psu = 25,
                              p = c(Never = 0.06, Former = 0.10, Current = 0.14)) {
  n <- n_strata * 2 * per_psu
  smoke <- sample(c("Never", "Former", "Current"), n, replace = TRUE,
                  prob = c(0.65, 0.25, 0.10))
  df <- tibble(
    smoke = factor(smoke, levels = c("Never", "Former", "Current")),
    y = rbinom(n, 1, p[smoke]),
    strata = rep(1:n_strata, each = 2 * per_psu),
    psu = rep(rep(1:2, each = per_psu), times = n_strata),
    w = 1
  )
  return(df)
}

#' Repeat the simulation and summarize bias and CI coverage
#'
#' @param n_sims Number of simulated data sets (proposal: 200).
#' @param n_reps Bootstrap replicates per data set.
#' @param true_gap The planted current - never gap in percentage points.
#' @param seed Random seed.
#' @return List with a summary tibble and the per-simulation results.
run_simulation_check <- function(n_sims = 200, n_reps = 100, true_gap = 8, seed = 2026) {
  set.seed(seed)
  sims <- data.frame(estimate = rep(0, n_sims), se = rep(0, n_sims),
                     covers = rep(FALSE, n_sims))
  for (s in 1:n_sims) {
    df <- simulate_analytic()
    d <- svydesign(ids = ~psu, strata = ~strata, weights = ~w, nest = TRUE, data = df)
    rep_d <- as.svrepdesign(d, type = "bootstrap", replicates = n_reps)
    res <- diff_with_se(rep_d, "y", covars = NULL)
    row <- res[res$contrast == "current_vs_never", ]
    sims$estimate[s] <- row$estimate
    sims$se[s] <- row$se
    sims$covers[s] <- row$lower <= true_gap & true_gap <= row$upper
  }
  summary <- tibble(
    n_sims = n_sims,
    true_gap = true_gap,
    mean_estimate = mean(sims$estimate),
    mean_se = mean(sims$se),
    sd_of_estimates = sd(sims$estimate),
    coverage = mean(sims$covers)
  )
  return(list(summary = summary, sims = sims))
}
