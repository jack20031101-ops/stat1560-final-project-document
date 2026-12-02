# 05_sensitivity.R
# Step 5: rerun steps 1-4 at other cutoffs.

#' Sensitivity analysis over cutoffs and outcomes
#'
#' @description For every cutoff x outcome setting, rebuilds the 0/1 outcome
#'   at the new cutoff and reruns the prevalence, both models, and the
#'   bootstrap SEs. Uses imputation 1 only to limit run time, so between-
#'   imputation uncertainty is not included (a simplified analysis).
#' @param design Linearization design on the full file.
#' @param rep_design Replicate design on the full file.
#' @param income Income file.
#' @param cutoffs Vector of cutoffs.
#' @param outcomes Vector of outcome prefixes, e.g. c("phq", "gad").
#' @param config Settings from make_config().
#' @return Tibble with one row per cutoff x outcome x model x contrast.
run_sensitivity <- function(design, rep_design, income, cutoffs, outcomes, config) {
  grid <- expand.grid(cutoff = cutoffs, outcome = outcomes, stringsAsFactors = FALSE)
  results <- vector("list", nrow(grid))
  design_1 <- design_with_income(design, income, 1)
  rep_1 <- design_with_income(rep_design, income, 1)

  for (i in 1:nrow(grid)) {
    prefix <- grid$outcome[i]
    cutoff <- grid$cutoff[i]
    items <- config$items[[prefix]]
    outcome <- paste0(prefix, "_elevated")
    flag <- paste0("in_", prefix, "_sample")

    # Rebuild the 0/1 outcome at this cutoff
    design_i <- design_1
    design_i$variables <- score_scale(design_i$variables, items, cutoff, prefix)
    rep_i <- rep_1
    rep_i$variables <- score_scale(rep_i$variables, items, cutoff, prefix)

    sub <- subset_sample(design_i, flag)
    rep_sub <- subset_sample(rep_i, flag)
    overall <- svymean(as.formula(paste0("~", outcome)), sub)

    model1 <- diff_with_se(rep_sub, outcome, covars = NULL) %>% mutate(model = "Model 1")
    model2 <- diff_with_se(rep_sub, outcome, config$covariates) %>% mutate(model = "Model 2")

    results[[i]] <- bind_rows(model1, model2) %>%
      mutate(outcome = prefix, cutoff = cutoff,
             overall_prev = 100 * unname(coef(overall)), .before = 1)
    message("  sensitivity ", i, " of ", nrow(grid), " done")
  }
  return(bind_rows(results))
}
