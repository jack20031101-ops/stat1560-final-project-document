fake_complete_missing <- function(n = 2000, seed = 201) {
  set.seed(seed)
  df <- data.frame(
    smoke = factor(sample(c("never", "former", "current"), n, replace = TRUE),
                   levels = c("never", "former", "current")),
    age = runif(n, 18, 85),
    sex = factor(sample(c("female", "male"), n, replace = TRUE)),
    race_eth = factor(sample(c("white", "black", "hispanic", "other"),
                             n, replace = TRUE)),
    region = factor(sample(c("northeast", "midwest", "south", "west"),
                           n, replace = TRUE)),
    educ = factor(sample(c("less_than_hs", "hs_ged", "some_college", "bachelor_plus"),
                         n, replace = TRUE),
                  levels = c("less_than_hs", "hs_ged", "some_college", "bachelor_plus"))
  )
  for (item in paste0("phq", 1:8)) df[[item]] <- sample(0:3, n, replace = TRUE)
  df
}

test_that("scale scoring handles complete rows and prorating boundaries", {
  items <- rbind(
    c(1, 2, 3, 0, 1, 2, 3, 0),
    c(1, 2, 3, 0, 1, 2, 3, NA),
    c(1, 2, 3, 0, 1, 2, NA, NA),
    c(1, 2, 3, 0, 1, NA, NA, NA)
  )
  expect_equal(score_scale(items, "complete"), c(12, NA, NA, NA))
  expect_equal(score_scale(items, "prorate", max_missing = 2),
               c(12, 12 / 7 * 8, 9 / 6 * 8, NA))
  expect_true(is.na(score_scale(items[3, , drop = FALSE], "prorate", max_missing = 1)))
})

test_that("calibration attains target average probabilities", {
  set.seed(202)
  lin_pred <- rnorm(1000)
  for (target in c(0.04, 0.15, 0.30)) {
    intercept <- calibrate_intercept(lin_pred, target)
    expect_lt(abs(mean(plogis(intercept + lin_pred)) - target), 1e-6)
  }
  expect_error(calibrate_intercept(lin_pred, 0))
  expect_error(calibrate_intercept(lin_pred, 1))
})

test_that("imposed missingness preserves covariates and matches the requested rate", {
  df <- fake_complete_missing()
  items <- paste0("phq", 1:8)
  covars <- c("age", "sex", "race_eth", "region", "educ")
  for (mechanism in 1:3) {
    expect_identical(impose_missing(df, mechanism, rate = 0), df)
    set.seed(210 + mechanism)
    rates <- replicate(30, {
      got <- impose_missing(df, mechanism, rate = 0.15)
      expect_identical(got[covars], df[covars])
      smoke_missing <- is.na(got$smoke)
      item_missing <- rowSums(is.na(got[items]))
      expect_true(all(item_missing[smoke_missing] == 8))
      incomplete <- smoke_missing | item_missing > 0
      expect_true(all(item_missing[!smoke_missing & incomplete] >= 1))
      mean(incomplete)
    })
    expect_lt(abs(mean(rates) - 0.15), 0.01)
  }
})

test_that("MCAR uses the requested break-off share and accepts its numeric code", {
  df <- fake_complete_missing()
  items <- paste0("phq", 1:8)
  set.seed(220)
  breakoff_shares <- replicate(30, {
    got <- impose_missing(df, "MCAR", rate = 0.30)
    smoke_missing <- is.na(got$smoke)
    item_missing <- rowSums(is.na(got[items]))
    incomplete <- smoke_missing | item_missing > 0
    expect_true(all(item_missing[smoke_missing] == 8))
    expect_true(all(item_missing[!smoke_missing & incomplete] >= 1))
    mean(smoke_missing[incomplete])
  })
  expect_lt(abs(mean(breakoff_shares) - 0.75), 0.03)

  set.seed(221)
  named <- impose_missing(df, "MCAR", rate = 0.15)
  set.seed(221)
  numbered <- impose_missing(df, 1, rate = 0.15)
  expect_identical(named, numbered)
})

test_that("MAR and MNAR select adults using their intended predictors", {
  df <- fake_complete_missing()
  items <- paste0("phq", 1:8)
  set.seed(230)
  mar <- impose_missing(df, "MAR", rate = 0.30)
  mar_incomplete <- is.na(mar$smoke) | rowSums(is.na(mar[items])) > 0
  low_educ <- df$educ %in% c("less_than_hs", "hs_ged")
  expect_gt(mean(mar_incomplete[low_educ]), mean(mar_incomplete[!low_educ]))

  set.seed(231)
  mnar <- impose_missing(df, "MNAR", rate = 0.30)
  mnar_incomplete <- is.na(mnar$smoke) | rowSums(is.na(mnar[items])) > 0
  original_totals <- rowSums(df[items])
  expect_gt(mean(original_totals[mnar_incomplete]), mean(original_totals[!mnar_incomplete]))
})

test_that("imposing missingness rejects an already incomplete input", {
  df <- fake_complete_missing()
  missing_smoke <- df
  missing_smoke$smoke[1] <- NA
  missing_item <- df
  missing_item$phq1[1] <- NA
  for (mechanism in 1:3) {
    expect_error(impose_missing(missing_smoke, mechanism, 0.15), "expects complete data")
    expect_error(impose_missing(missing_item, mechanism, 0.15), "expects complete data")
  }
})

test_that("missing-data methods return complete analysis data and preserve observations", {
  original <- fake_complete_missing(n = 600, seed = 240)
  items <- paste0("phq", 1:8)
  covars <- c("age", "sex", "race_eth", "region", "educ")
  columns <- c("smoke", covars, "score", "elevated")
  set.seed(241)
  incomplete <- impose_missing(original, "MAR", rate = 0.15)
  cc <- handle_missing(incomplete, "cc")
  prorated <- handle_missing(incomplete, "prorate")
  imputed <- handle_missing(incomplete, "mi", m = 3, seed = 242)
  expect_type(cc, "list")
  expect_type(prorated, "list")
  expect_type(imputed, "list")
  expect_length(cc, 1)
  expect_length(prorated, 1)
  expect_length(imputed, 3)

  for (got in c(cc, prorated, imputed)) {
    expect_s3_class(got, "data.frame")
    expect_identical(names(got), columns)
    expect_false(anyNA(got))
    expect_identical(got$elevated, as.integer(got$score >= 10))
    expect_identical(levels(got$smoke), c("never", "former", "current"))
    expect_true(all(as.character(got$smoke) %in% c("never", "former", "current")))
    expect_true(all(got$score >= 0 & got$score <= 24))
  }

  cc_rows <- !is.na(incomplete$smoke) & complete.cases(incomplete[items])
  expected_cc <- original[cc_rows, c("smoke", covars)]
  expected_cc$score <- rowSums(original[cc_rows, items])
  expected_cc$elevated <- as.integer(expected_cc$score >= 10)
  rownames(expected_cc) <- NULL
  expect_identical(cc[[1]], expected_cc)
  expect_gte(nrow(prorated[[1]]), nrow(cc[[1]]))

  observed_smoke <- !is.na(incomplete$smoke)
  observed_items <- complete.cases(incomplete[items])
  for (got in imputed) {
    expect_equal(nrow(got), nrow(original))
    expect_identical(got$smoke[observed_smoke], original$smoke[observed_smoke])
    expect_equal(got$score[observed_items], unname(rowSums(original[observed_items, items])))
  }

  complete_cc <- handle_missing(original, "cc")[[1]]
  complete_mi <- handle_missing(original, "mi", m = 3, seed = 243)
  expect_length(complete_mi, 3)
  for (got in complete_mi) expect_identical(got, complete_cc)
})

test_that("missingness descriptions count complete, break-off, and skipped rows", {
  df <- fake_complete_missing(n = 6, seed = 250)
  items <- paste0("phq", 1:8)
  df$smoke[3:4] <- NA
  df[3:4, items] <- NA
  df$phq1[5] <- NA
  df$phq8[6] <- NA
  got <- describe_missing(df)$overall
  expect_identical(as.character(got$pattern), c("complete", "breakoff", "skipped"))
  expect_equal(got$n, c(2, 2, 2))
  expect_equal(got$share, rep(1 / 3, 3))
  expect_equal(sum(got$share), 1)
})
