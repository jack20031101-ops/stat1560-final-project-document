# 04_analyze.R
# Step 4: weighted prevalence, logistic models, predicted prevalence
# differences with bootstrap SEs, and Rubin's rules across imputations.

#' Keep one analytic sample inside a design
#'
#' @description Uses subset() on a design built on the full file, so the
#'   strata and PSUs of the whole sample are kept for variance estimation.
#' @param design Survey design or replicate design.
#' @param flag Name of a TRUE/FALSE column, e.g. "in_phq_sample".
#' @return The subsetted design.
subset_sample <- function(design, flag) {
  if (!(flag %in% names(design$variables))) {
    stop("Sample flag not found: ", flag)
  }
  keep <- design$variables[[flag]]
  return(subset(design, keep))
}

#' Weighted prevalence of an outcome by smoking group
#'
#' @param design Survey design restricted to the analytic sample.
#' @param outcome Name of a 0/1 outcome column, e.g. "phq_elevated".
#' @return Tibble: smoke, n (unweighted), prevalence and 95% CI in percent.
weighted_prev <- function(design, outcome) {
  if (!(outcome %in% names(design$variables))) {
    stop("Outcome not found: ", outcome)
  }
  f <- as.formula(paste0("~", outcome))
  est <- svyby(f, ~smoke, design, svymean)
  ci <- confint(est)
  counts <- svyby(f, ~smoke, design, unwtd.count)
  out <- tibble(
    smoke = factor(est$smoke, levels = c("Never", "Former", "Current")),
    n = counts$counts,
    prevalence = 100 * est[[outcome]],
    lower = 100 * ci[, 1],
    upper = 100 * ci[, 2]
  )
  return(out)
}

#' Rao-Scott test of smoking group by outcome
#'
#' @param design Survey design restricted to the analytic sample.
#' @param outcome Name of the 0/1 outcome column.
#' @return Tibble with the F statistic, degrees of freedom, and p-value.
rao_scott <- function(design, outcome) {
  test <- svychisq(as.formula(paste0("~smoke + ", outcome)), design)
  out <- tibble(
    statistic = unname(test$statistic),
    df1 = unname(test$parameter[1]),
    df2 = unname(test$parameter[2]),
    p_value = unname(test$p.value)
  )
  return(out)
}

#' Build a model formula
#'
#' @param outcome Outcome column name.
#' @param covars Covariate names, or NULL for smoking only.
#' @return A formula such as phq_elevated ~ smoke + age_group + sex.
make_formula <- function(outcome, covars = NULL) {
  rhs <- paste(c("smoke", covars), collapse = " + ")
  return(as.formula(paste(outcome, "~", rhs)))
}

#' Fit Model 1 (smoking only) and Model 2 (smoking + covariates)
#'
#' @param design Survey design restricted to the analytic sample.
#' @param outcome Outcome column name.
#' @param covars Covariate names for Model 2.
#' @return List with model1 and model2 (svyglm objects).
fit_models <- function(design, outcome, covars) {
  model1 <- svyglm(make_formula(outcome), design = design, family = quasibinomial())
  model2 <- svyglm(make_formula(outcome, covars), design = design, family = quasibinomial())
  return(list(model1 = model1, model2 = model2))
}

#' Log odds ratios and SEs from a fitted model
#'
#' @param model A svyglm object.
#' @return Tibble: term, log_or, se (intercept removed).
coef_table <- function(model) {
  est <- coef(model)
  se <- sqrt(diag(vcov(model)))
  out <- tibble(term = names(est), log_or = unname(est), se = unname(se))
  return(out[out$term != "(Intercept)", ])
}

#' Predicted prevalence differences by smoking group
#'
#' @description Sets everyone's smoking status to Never, Former, and Current in
#'   turn, predicts each adult's probability, and takes the weighted mean.
#' @param model Fitted logistic model (glm or svyglm).
#' @param df Data the model was fitted on.
#' @param w Weights, one per row of df (full-sample or replicate weights).
#' @return Named vector in percentage points: current_vs_never, former_vs_never.
predicted_diff <- function(model, df, w) {
  if (length(w) != nrow(df)) {
    stop("w must have one weight per row of df")
  }
  if (any(w < 0)) {
    stop("weights cannot be negative")
  }
  groups <- c("Never", "Former", "Current")
  prev <- rep(0, 3)
  names(prev) <- groups
  for (g in groups) {
    df_g <- df
    df_g$smoke <- factor(g, levels = groups)
    p <- as.numeric(predict(model, newdata = df_g, type = "response", se.fit = FALSE))
    prev[g] <- sum(w * p) / sum(w)
  }
  out <- c(current_vs_never = 100 * (prev[["Current"]] - prev[["Never"]]),
           former_vs_never = 100 * (prev[["Former"]] - prev[["Never"]]))
  return(out)
}

#' Predicted differences with bootstrap standard errors
#'
#' @description withReplicates() calls theta() once with the full-sample
#'   weights (the estimate) and once per replicate. In every call the model
#'   is refitted AND the predictions are averaged with that call's weights.
#' @param rep_design Replicate design restricted to the analytic sample.
#' @param outcome Outcome column name.
#' @param covars Covariates, or NULL for Model 1.
#' @return Tibble: contrast, estimate, se, lower, upper (percentage points).
diff_with_se <- function(rep_design, outcome, covars = NULL) {
  f <- make_formula(outcome, covars)
  theta <- function(w, data) {
    keep <- w > 0
    d <- data[keep, ]
    # Rescale to mean 1: estimates do not change, but glm() needs this to
    # converge (raw NHIS weights are in the thousands). svyglm() does the same.
    # glm() looks for the weights inside the data, so store them as a column.
    d$rep_weight <- w[keep] / mean(w[keep])
    fit <- glm(f, data = d, weights = rep_weight, family = quasibinomial())
    return(predicted_diff(fit, d, d$rep_weight))
  }
  res <- withReplicates(rep_design, theta)
  est <- coef(res)
  se <- SE(res)
  out <- tibble(
    contrast = names(est),
    estimate = unname(est),
    se = unname(se),
    lower = unname(est) - qnorm(0.975) * unname(se),
    upper = unname(est) + qnorm(0.975) * unname(se)
  )
  return(out)
}

#' Combine estimates across imputations with Rubin's rules
#'
#' @description Pooled estimate = mean of the M estimates. Total variance =
#'   within + (1 + 1/M) * between. Degrees of freedom follow Barnard and
#'   Rubin (1999), using the design degrees of freedom as df_com.
#' @param est Vector of M estimates (one per imputation).
#' @param se Vector of M standard errors.
#' @param df_com Complete-data degrees of freedom (Inf for none).
#' @return Tibble: estimate, se, df, lower, upper, within_var, between_var.
pool_rubin <- function(est, se, df_com = Inf) {
  if (length(est) != length(se)) {
    stop("est and se must have the same length")
  }
  if (length(est) < 2) {
    stop("need at least 2 imputations")
  }
  if (any(is.na(est)) | any(is.na(se)) | any(se < 0)) {
    stop("est and se must be non-missing, and se must be non-negative")
  }
  m <- length(est)
  q_bar <- mean(est)
  w_bar <- mean(se^2)
  b <- var(est)
  t_var <- w_bar + (1 + 1 / m) * b

  lambda <- ifelse(t_var > 0, (1 + 1 / m) * b / t_var, 0)
  df_old <- ifelse(lambda > 0, (m - 1) / lambda^2, Inf)
  df_obs <- ifelse(is.infinite(df_com), Inf,
                   (df_com + 1) / (df_com + 3) * df_com * (1 - lambda))
  df <- 1 / (1 / df_old + 1 / df_obs)
  t_crit <- qt(0.975, df)

  out <- tibble(
    estimate = q_bar,
    se = sqrt(t_var),
    df = df,
    lower = q_bar - t_crit * sqrt(t_var),
    upper = q_bar + t_crit * sqrt(t_var),
    within_var = w_bar,
    between_var = b
  )
  return(out)
}

#' Run every analysis for one outcome
#'
#' @param design Linearization design on the full file (no income yet).
#' @param rep_design Replicate design on the full file (no income yet).
#' @param income Income file.
#' @param prefix "phq" or "gad".
#' @param config Settings from make_config().
#' @return List of result tables for this outcome.
analyze_outcome <- function(design, rep_design, income, prefix, config) {
  outcome <- paste0(prefix, "_elevated")
  flag <- paste0("in_", prefix, "_sample")
  df_com <- degf(design)

  # Prevalence, test, and Model 1 do not use income, so they run once
  sub <- subset_sample(design_with_income(design, income, 1), flag)
  prevalence <- weighted_prev(sub, outcome)
  test <- rao_scott(sub, outcome)
  rep_sub <- subset_sample(design_with_income(rep_design, income, 1), flag)
  unadjusted <- diff_with_se(rep_sub, outcome, covars = NULL)
  or_model1 <- coef_table(fit_models(sub, outcome, config$covariates)$model1)

  # Model 2 uses income, so it runs once per imputation
  n_imp <- config$n_imp
  diff_list <- vector("list", n_imp)
  coef_list <- vector("list", n_imp)
  for (m in 1:n_imp) {
    sub_m <- subset_sample(design_with_income(design, income, m), flag)
    rep_m <- subset_sample(design_with_income(rep_design, income, m), flag)
    diff_list[[m]] <- diff_with_se(rep_m, outcome, config$covariates) %>% mutate(imputation = m)
    coef_list[[m]] <- coef_table(fit_models(sub_m, outcome, config$covariates)$model2) %>%
      mutate(imputation = m)
    message("  ", prefix, ": imputation ", m, " of ", n_imp, " done")
  }
  adjusted_by_imp <- bind_rows(diff_list)
  coefs_by_imp <- bind_rows(coef_list)

  adjusted <- vector("list", 2)
  contrasts <- c("current_vs_never", "former_vs_never")
  for (i in 1:2) {
    rows <- adjusted_by_imp[adjusted_by_imp$contrast == contrasts[i], ]
    adjusted[[i]] <- pool_rubin(rows$estimate, rows$se, df_com) %>%
      mutate(contrast = contrasts[i], .before = 1)
  }
  adjusted <- bind_rows(adjusted)

  terms <- unique(coefs_by_imp$term)
  or_list <- vector("list", length(terms))
  for (i in seq_along(terms)) {
    rows <- coefs_by_imp[coefs_by_imp$term == terms[i], ]
    or_list[[i]] <- pool_rubin(rows$log_or, rows$se, df_com) %>%
      mutate(term = terms[i], .before = 1)
  }
  or_model2 <- bind_rows(or_list)

  return(list(
    outcome = prefix,
    n = sum(sub$variables[[flag]]),
    prevalence = prevalence,
    rao_scott = test,
    unadjusted = unadjusted,
    adjusted = adjusted,
    adjusted_by_imp = adjusted_by_imp,
    or_model1 = or_model1,
    or_model2 = or_model2
  ))
}

#' Run the main analysis for both outcomes
#'
#' @param clean_data Cleaned full Sample Adult data from clean_nhis().
#' @param income Income file from load_nhis().
#' @param config Settings from make_config().
#' @return List with one element per outcome (phq, gad) plus the designs.
run_main_analysis <- function(clean_data, income, config) {
  design <- make_design(clean_data)
  rep_design <- make_rep_design(design, n_reps = config$n_reps, seed = config$seed)
  results <- list()
  for (prefix in c("phq", "gad")) {
    message("Analyzing ", prefix)
    results[[prefix]] <- analyze_outcome(design, rep_design, income, prefix, config)
  }
  results$design <- design
  results$rep_design <- rep_design
  return(results)
}
