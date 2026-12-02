# test_unit.R
# Unit checks: each function on small inputs with known answers.

config <- make_config()

test_that("score_scale: all 1s give 0 and all 4s give 24", {
  items <- config$items$phq
  df <- as.data.frame(matrix(c(rep(1, 8), rep(4, 8)), nrow = 2, byrow = TRUE))
  names(df) <- items
  out <- score_scale(df, items, cutoff = 10, prefix = "phq")
  expect_equal(out$phq_total, c(0, 24))
  expect_equal(out$phq_elevated, c(0, 1))
})

test_that("score_scale: codes 7, 8, 9 or a missing item make the total NA", {
  items <- config$items$phq
  df <- as.data.frame(matrix(1, nrow = 4, ncol = 8))
  names(df) <- items
  df[1, 2] <- 7
  df[2, 5] <- 8
  df[3, 8] <- 9
  df[4, 1] <- NA
  out <- score_scale(df, items, cutoff = 10, prefix = "phq")
  expect_true(all(is.na(out$phq_total)))
  expect_true(all(is.na(out$phq_elevated)))
})

test_that("score_scale: totals 9 and 10 fall on either side of the cutoff", {
  items <- config$items$phq
  # total 9: three items at code 4 (3 points each); total 10: add one item at code 2
  row9 <- c(4, 4, 4, 1, 1, 1, 1, 1)
  row10 <- c(4, 4, 4, 2, 1, 1, 1, 1)
  df <- as.data.frame(rbind(row9, row10))
  names(df) <- items
  out <- score_scale(df, items, cutoff = 10, prefix = "phq")
  expect_equal(out$phq_total, c(9, 10))
  expect_equal(out$phq_elevated, c(0, 1))
})

test_that("score_scale: GAD-7 works with 7 items (max 21)", {
  items <- config$items$gad
  df <- as.data.frame(matrix(4, nrow = 1, ncol = 7))
  names(df) <- items
  out <- score_scale(df, items, cutoff = 10, prefix = "gad")
  expect_equal(out$gad_total, 21)
})

test_that("recode_smoking maps every code", {
  out <- recode_smoking(c(1, 2, 3, 4, 5, 9))
  expect_equal(as.character(out), c("Current", "Current", "Former", "Never", NA, NA))
  expect_equal(levels(out), c("Never", "Former", "Current"))
})

test_that("recode_covariates turns refused / don't know codes into NA", {
  df <- tibble(AGEP_A = c(30, 85, 97), SEX_A = c(1, 2, 9), HISPALLP_A = c(2, 6, 1),
               REGION = c(1, 3, 4), EDUCP_A = c(4, 8, 99))
  out <- recode_covariates(df)
  expect_equal(as.character(out$age_group), c("30-44", "65+", NA))
  expect_equal(as.character(out$sex), c("Male", "Female", NA))
  expect_equal(as.character(out$race_eth), c("NH White", "NH other or multiple", "Hispanic"))
  expect_equal(as.character(out$educ), c("High school or GED", "Bachelor's or higher", NA))
})

test_that("pool_rubin: 10 identical estimates give that value and zero between variance", {
  out <- pool_rubin(rep(5, 10), rep(2, 10))
  expect_equal(out$estimate, 5)
  expect_equal(out$between_var, 0)
  expect_equal(out$se, 2)
})

test_that("pool_rubin matches a 3-imputation example worked by hand", {
  # est = 1, 2, 3; se = 1, 1, 1
  # mean = 2; within = 1; between = var(1, 2, 3) = 1
  # total = 1 + (1 + 1/3) * 1 = 7/3; se = sqrt(7/3) = 1.5275
  out <- pool_rubin(c(1, 2, 3), c(1, 1, 1))
  expect_equal(out$estimate, 2)
  expect_equal(out$within_var, 1)
  expect_equal(out$between_var, 1)
  expect_equal(out$se, sqrt(7 / 3), tolerance = 1e-10)
  # with no df_com, df = (m - 1) / lambda^2, lambda = (4/3) / (7/3) = 4/7
  expect_equal(out$df, 2 / (4 / 7)^2, tolerance = 1e-10)
})

test_that("predicted_diff with equal weights matches a hand calculation", {
  set.seed(1)
  df <- tibble(smoke = factor(sample(c("Never", "Former", "Current"), 300, replace = TRUE),
                              levels = c("Never", "Former", "Current")),
               y = rbinom(300, 1, 0.3))
  fit <- glm(y ~ smoke, data = df, family = binomial())
  out <- predicted_diff(fit, df, rep(1, 300))
  # with smoking only, predicted prevalence = observed group mean
  hand <- 100 * (mean(df$y[df$smoke == "Current"]) - mean(df$y[df$smoke == "Never"]))
  expect_equal(unname(out["current_vs_never"]), hand, tolerance = 1e-6)
})

test_that("weighted_prev with all weights = 1 equals the unweighted mean", {
  set.seed(2)
  df <- tibble(smoke = factor(rep(c("Never", "Former", "Current"), each = 40),
                              levels = c("Never", "Former", "Current")),
               y = rbinom(120, 1, 0.2), w = 1, strat = rep(1:4, each = 30), psu = rep(1:2, 60),
               in_sample = TRUE)
  d <- svydesign(ids = ~psu, strata = ~strat, weights = ~w, nest = TRUE, data = df)
  out <- weighted_prev(d, "y")
  hand <- 100 * tapply(df$y, df$smoke, mean)
  expect_equal(out$prevalence, unname(as.vector(hand)))
  expect_equal(out$n, c(40, 40, 40))
})

test_that("bad inputs give clear errors", {
  items <- config$items$phq
  df <- as.data.frame(matrix(1, nrow = 2, ncol = 8))
  names(df) <- items
  expect_error(score_scale(df, c(items, "PHQ89_A")), "Item columns not found")
  expect_error(score_scale(df, items, cutoff = 30), "cutoff must be")
  expect_error(recode_smoking(c("1", "2")), "numeric")
  expect_error(pool_rubin(c(1, 2), c(1)), "same length")
  expect_error(pool_rubin(c(1, 2), c(1, -1)), "non-negative")
  expect_error(predicted_diff(NULL, df, c(1, 1, 1)), "one weight per row")
  income <- tibble(HHX = c("H1", "H2"), IMPNUM_A = 1, POVRATTC_A = c(1, 2))
  expect_error(add_income(tibble(HHX = c("H1", "H2")), income, 11), "not in the income file")
  income_dup <- tibble(HHX = c("H1", "H1"), IMPNUM_A = 1, POVRATTC_A = c(1, 2))
  expect_error(add_income(tibble(HHX = c("H1", "H2")), income_dup, 1), "more than one row")
  expect_error(load_nhis("no_such_file.csv", "no_such_file.csv"), "not found")
})
