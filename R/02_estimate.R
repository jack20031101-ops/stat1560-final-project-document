# 02_estimate.R: estimate the smoking gap on one complete data set,
# and pool estimates across imputations.
#
# Used by both the simulation (glm, no design) and the real-data
# analysis (svyglm with a survey design).


#' Average predicted difference between smoking groups (g-computation)
#'
#' Sets every adult's smoking status to each level in turn, predicts the
#' probability of the outcome, and averages the differences from "never".
#'
#' @param model Fitted logistic model (`glm` or `svyglm`) with a factor
#'   `smoke` whose levels are "never", "former", "current".
#' @param df Data the averages are taken over (complete, no NA).
#' @param w Optional weights for the average; equal weights by default.
#' @return Named vector `c(current = , former = )`: differences from never
#'   smokers on the probability scale (multiply by 100 for points).
predicted_diff <- function(model, df, w = NULL) {
  p <- predict_by_smoke(model, df)
  w <- check_weights(w, nrow(df))
  c(current = sum(w * (p[, "current"] - p[, "never"])) / sum(w),
    former  = sum(w * (p[, "former"]  - p[, "never"])) / sum(w))
}


#' Delta-method SE of the average predicted difference
#'
#' The gap is a function of the coefficients, so its variance has two parts:
#' uncertainty in the coefficients (gradient' V gradient) and the variability
#' of the individual differences that are averaged.
#'
#' @inheritParams predicted_diff
#' @return Named vector `c(current = , former = )` of standard errors.
gap_delta_se <- function(model, df, w = NULL) {
  w <- check_weights(w, nrow(df))
  w <- w / sum(w)
  V <- stats::vcov(model)
  X <- design_by_smoke(model, df)
  p <- predict_by_smoke(model, df)

  se_one <- function(level) {
    d_i <- p[, level] - p[, "never"]
    # derivative of plogis(x'b) is p(1 - p) x
    grad <- colSums(w * (p[, level] * (1 - p[, level]) * X[[level]] -
                         p[, "never"] * (1 - p[, "never"]) * X[["never"]]))
    var_coef <- as.numeric(t(grad) %*% V %*% grad)
    var_avg  <- sum(w^2 * (d_i - sum(w * d_i))^2)
    sqrt(var_coef + var_avg)
  }
  c(current = se_one("current"), former = se_one("former"))
}


#' Fit the logistic model and estimate the gaps and odds ratios
#'
#' @param df One complete data set (no NA in the outcome, smoke, covars).
#' @param outcome Name of a 0/1 outcome column, e.g. "dep".
#' @param covars Character vector of covariate names (may be empty).
#' @param design Optional survey design. NULL fits `glm()` (simulation).
#' @return Data frame with one row per comparison (current, former vs
#'   never): gap, gap_se (probability scale), lor, lor_se (log odds ratio).
estimate_gap <- function(df, outcome, covars, design = NULL) {
  stopifnot(is.data.frame(df), outcome %in% names(df), "smoke" %in% names(df),
            all(covars %in% names(df)))
  if (!identical(levels(df$smoke), c("never", "former", "current"))) {
    stop("`smoke` must be a factor with levels never, former, current")
  }
  if (anyNA(df[c(outcome, "smoke", covars)])) {
    stop("estimate_gap() needs complete data; handle missing values first")
  }
  if (!is.null(design)) {
    stop("design-based estimation is added with the real-data analysis (04_real.R)")
  }

  form <- stats::reformulate(c("smoke", covars), response = outcome)
  fit <- stats::glm(form, family = stats::binomial(), data = df)

  coefs <- stats::coef(fit)[c("smokecurrent", "smokeformer")]
  ses <- sqrt(diag(stats::vcov(fit)))[c("smokecurrent", "smokeformer")]

  data.frame(
    term   = c("current", "former"),
    gap    = unname(predicted_diff(fit, df)),
    gap_se = unname(gap_delta_se(fit, df)),
    lor    = unname(coefs),
    lor_se = unname(ses)
  )
}


#' Pool estimates across imputations with Rubin's rules
#'
#' @param est Vector of m estimates of one quantity.
#' @param se Vector of their m standard errors.
#' @param level Confidence level of the interval.
#' @return Named vector: est, se, lower, upper, df.
pool_rubin <- function(est, se, level = 0.95) {
  stopifnot(is.numeric(est), is.numeric(se), length(est) == length(se),
            length(est) >= 1, all(se >= 0))
  m <- length(est)
  q_bar <- mean(est)
  W <- mean(se^2)                        # within-imputation variance
  B <- if (m > 1) stats::var(est) else 0 # between (var() of one number is NA)
  total <- W + (1 + 1 / m) * B

  # Rubin (1987) degrees of freedom; infinite when imputations agree
  df <- if (B > 0) (m - 1) * (1 + W / ((1 + 1 / m) * B))^2 else Inf
  crit <- if (is.finite(df)) stats::qt(1 - (1 - level) / 2, df) else
    stats::qnorm(1 - (1 - level) / 2)

  c(est = q_bar, se = sqrt(total),
    lower = q_bar - crit * sqrt(total), upper = q_bar + crit * sqrt(total),
    df = df)
}


# Helpers ----------------------------------------------------------------

#' Predicted probabilities with everyone set to each smoking level
#' @return n x 3 matrix with columns never, former, current.
predict_by_smoke <- function(model, df) {
  lv <- c("never", "former", "current")
  sapply(lv, function(level) {
    d <- df
    d$smoke <- factor(level, levels = lv)
    as.numeric(stats::predict(model, newdata = d, type = "response"))
  })
}

#' Model matrices with everyone set to each smoking level
#' @return List of three model matrices named never, former, current.
design_by_smoke <- function(model, df) {
  lv <- c("never", "former", "current")
  tt <- stats::delete.response(stats::terms(model))
  out <- lapply(lv, function(level) {
    d <- df
    d$smoke <- factor(level, levels = lv)
    stats::model.matrix(tt, d, xlev = model$xlevels)
  })
  names(out) <- lv
  out
}

#' Default to equal weights and check length
check_weights <- function(w, n) {
  if (is.null(w)) return(rep(1, n))
  stopifnot(is.numeric(w), length(w) == n, all(w >= 0))
  w
}
