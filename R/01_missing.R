score_scale <- function(items, method = c("complete", "prorate"), max_missing = 2) {
  method <- match.arg(method)
  items <- as.matrix(items)
  stopifnot(is.numeric(items), max_missing >= 0)
  k <- ncol(items)
  n_miss <- rowSums(is.na(items))
  
  if (method == "complete") {
    total <- rowSums(items)
  } else {
    total <- rowMeans(items, na.rm = TRUE) * k
    total[n_miss > max_missing] <- NA
  }
  total
}

calibrate_intercept <- function(lin_pred, target) {
  stopifnot(is.numeric(lin_pred), !anyNA(lin_pred), target > 0, target < 1)
  f <- function(a) mean(stats::plogis(a + lin_pred)) - target
  stats::uniroot(f, interval = c(-30, 30), tol = 1e-10)$root
}

impose_missing <- function(df, mechanism, rate, items = paste0("phq", 1:8),
                           breakoff_share = 0.75,
                           skip_probs = default_skip_probs(length(items)),
                           beta_mar = c(age = -0.5, low_educ = 0.8),
                           beta_mnar = 0.8) {
  mechanism <- mechanism_name(mechanism)
  stopifnot(is.data.frame(df), all(c("smoke", items) %in% names(df)),
            rate >= 0, rate < 1, breakoff_share >= 0, breakoff_share <= 1,
            length(skip_probs) == length(items))
  if (rate == 0) return(df)
  if (anyNA(df[c("smoke", items)])) stop("impose_missing() expects complete data")
  
  n <- nrow(df)
  lin_pred <- switch(mechanism,
                     MCAR = rep(0, n),
                     MAR  = beta_mar[["age"]] * as.numeric(scale(df$age)) +
                       beta_mar[["low_educ"]] * (df$educ %in% c("less_than_hs", "hs_ged")),
                     MNAR = beta_mnar * as.numeric(scale(rowSums(df[items])))
  )
  a <- calibrate_intercept(lin_pred, rate)
  incomplete <- which(stats::rbinom(n, 1, stats::plogis(a + lin_pred)) == 1)
  
  breakoff <- incomplete[stats::runif(length(incomplete)) < breakoff_share]
  skipped <- setdiff(incomplete, breakoff)
  
  df$smoke[breakoff] <- NA
  df[breakoff, items] <- NA
  for (i in skipped) {
    k <- sample(seq_along(items), 1, prob = skip_probs)
    df[i, sample(items, k)] <- NA
  }
  df
}

handle_missing <- function(df, method = c("cc", "prorate", "mi"), m = 5,
                           items = paste0("phq", 1:8),
                           covars = c("age", "sex", "race_eth", "region", "educ"),
                           cutoff = 10, max_missing = 2, maxit = 5, seed = NA) {
  method <- match.arg(method)
  stopifnot(is.data.frame(df), all(c("smoke", items, covars) %in% names(df)), m >= 1)
  keep <- c("smoke", items, covars)
  d <- df[keep]
  
  if (method %in% c("cc", "prorate")) {
    d$score <- score_scale(d[items], if (method == "cc") "complete" else "prorate",
                           max_missing = max_missing)
    d <- d[!is.na(d$smoke) & !is.na(d$score) & stats::complete.cases(d[covars]), ]
    return(list(finish_scored(d, items, covars, cutoff)))
  }
  
  # Multiple imputation: nothing to impute -> m copies of the data
  if (!anyNA(d)) {
    d$score <- rowSums(d[items])
    return(rep(list(finish_scored(d, items, covars, cutoff)), m))
  }
  
  meth <- mice::make.method(d)
  meth["smoke"] <- if (anyNA(d$smoke)) "polyreg" else ""
  for (v in items) meth[v] <- if (anyNA(d[[v]])) "pmm" else ""
  imp <- mice::mice(d, m = m, method = meth, maxit = maxit, seed = seed,
                    printFlag = FALSE)
  lapply(seq_len(m), function(j) {
    dj <- mice::complete(imp, j)
    dj$score <- rowSums(dj[items])
    finish_scored(dj, items, covars, cutoff)
  })
}


describe_missing <- function(df, items = paste0("phq", 1:8),
                             by = c("sex", "race_eth", "educ", "age_group")) {
  stopifnot(all(c("smoke", items) %in% names(df)))
  df$pattern <- missing_pattern(df, items)
  if ("age_group" %in% by && !"age_group" %in% names(df)) {
    df$age_group <- cut(df$age, c(17, 34, 49, 64, Inf),
                        labels = c("18-34", "35-49", "50-64", "65+"))
  }
  
  overall <- as.data.frame(table(pattern = df$pattern), responseName = "n")
  overall$share <- overall$n / sum(overall$n)
  
  by_group <- do.call(rbind, lapply(by, function(v) {
    tab <- prop.table(table(df[[v]], df$pattern, useNA = "ifany"), margin = 1)
    out <- as.data.frame(tab, responseName = "share")
    names(out)[1:2] <- c("level", "pattern")
    cbind(variable = v, out)
  }))
  list(overall = overall, by_group = by_group)
}


#' Label each adult as complete, break-off, or skipped items
missing_pattern <- function(df, items) {
  any_item_na <- rowSums(is.na(df[items])) > 0
  factor(ifelse(is.na(df$smoke), "breakoff",
                ifelse(any_item_na, "skipped", "complete")),
         levels = c("complete", "breakoff", "skipped"))
}

#' Default probabilities of skipping 1..8 items, from the 2025 NHIS:
#' 133 skipped one, 23 two, 24 three to seven, 39 all eight.
default_skip_probs <- function(k = 8) {
  stopifnot(k == 8)
  counts <- c(133, 23, rep(24 / 5, 5), 39)
  counts / sum(counts)
}

#' Convert 1/2/3 or a name to "MCAR", "MAR", or "MNAR"
mechanism_name <- function(mechanism) {
  names3 <- c("MCAR", "MAR", "MNAR")
  if (is.numeric(mechanism)) {
    stopifnot(mechanism %in% 1:3)
    return(names3[mechanism])
  }
  mechanism <- toupper(mechanism)
  stopifnot(mechanism %in% names3)
  mechanism
}

#' Keep the analysis columns and add the 0/1 outcome
finish_scored <- function(d, items, covars, cutoff) {
  d$elevated <- as.integer(d$score >= cutoff)
  rownames(d) <- NULL
  d[c("smoke", covars, "score", "elevated")]
}
