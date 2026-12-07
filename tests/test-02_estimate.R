test_that("unadjusted gaps equal raw outcome proportion differences", {
  set.seed(101)
  n <- 3000
  smoke <- factor(sample(c("never", "former", "current"), n, replace = TRUE),
                  levels = c("never", "former", "current"))
  prob <- c(never = 0.10, former = 0.14, current = 0.19)[as.character(smoke)]
  df <- data.frame(smoke = smoke, y = rbinom(n, 1, prob))
  got <- estimate_gap(df, "y", character())
  props <- tapply(df$y, df$smoke, mean)
  expect_equal(got$gap, c(props[["current"]] - props[["never"]],
                          props[["former"]] - props[["never"]]))
})

test_that("adjusted gaps recover known effects with an irrelevant covariate", {
  set.seed(102)
  n <- 100000
  smoke <- factor(sample(c("never", "former", "current"), n, replace = TRUE),
                  levels = c("never", "former", "current"))
  age <- rnorm(n, 45, 12)
  prob <- c(never = 0.10, former = 0.13, current = 0.18)[as.character(smoke)]
  df <- data.frame(smoke = smoke, age = age, y = rbinom(n, 1, prob))
  got <- estimate_gap(df, "y", "age")
  expect_lt(abs(got$gap[got$term == "current"] - 0.08), 0.01)
  expect_lt(abs(got$gap[got$term == "former"] - 0.03), 0.01)
})

test_that("predicted differences are invariant to a common weight multiplier", {
  set.seed(103)
  n <- 1500
  smoke <- factor(sample(c("never", "former", "current"), n, replace = TRUE),
                  levels = c("never", "former", "current"))
  age <- rnorm(n)
  y <- rbinom(n, 1, plogis(-2 + 0.4 * age + 0.5 * (smoke == "former") +
                              0.8 * (smoke == "current")))
  df <- data.frame(smoke = smoke, age = age, y = y)
  fit <- glm(y ~ smoke + age, family = binomial(), data = df)
  expect_equal(predicted_diff(fit, df, rep(2, n)), predicted_diff(fit, df))
})

test_that("estimate_gap returns the documented rows and logistic coefficients", {
  set.seed(104)
  n <- 1800
  smoke <- factor(sample(c("never", "former", "current"), n, replace = TRUE),
                  levels = c("never", "former", "current"))
  age <- rnorm(n)
  y <- rbinom(n, 1, plogis(-2 + 0.25 * age + 0.55 * (smoke == "former") +
                              0.85 * (smoke == "current")))
  df <- data.frame(smoke = smoke, age = age, y = y)
  got <- estimate_gap(df, "y", "age")
  fit <- glm(y ~ smoke + age, family = binomial(), data = df)
  expect_true(is.data.frame(got))
  expect_equal(nrow(got), 2L)
  expect_equal(names(got), c("term", "gap", "gap_se", "lor", "lor_se"))
  expect_equal(got$term, c("current", "former"))
  expect_equal(got$lor, unname(coef(fit)[c("smokecurrent", "smokeformer")]))
})

test_that("estimate_gap rejects missing data, invalid smoke levels, and designs", {
  set.seed(105)
  n <- 120
  smoke <- factor(rep(c("never", "former", "current"), length.out = n),
                  levels = c("never", "former", "current"))
  base <- data.frame(smoke = smoke, y = rbinom(n, 1, 0.2), age = rnorm(n))
  missing <- base
  missing$y[1] <- NA
  expect_error(estimate_gap(missing, "y", "age"))
  wrong_levels <- base
  wrong_levels$smoke <- factor(as.character(wrong_levels$smoke),
                               levels = c("never", "current", "former"))
  expect_error(estimate_gap(wrong_levels, "y", "age"))
  expect_error(estimate_gap(base, "y", "age", design = list()))
})

test_that("delta standard errors agree with an ordinary bootstrap", {
  set.seed(106)
  n <- 3000
  smoke <- factor(sample(c("never", "former", "current"), n, replace = TRUE),
                  levels = c("never", "former", "current"))
  # Age is standardized for the simulated adult sample.
  age <- rnorm(n)
  eta <- -2.1 + 0.45 * age + 0.45 * (smoke == "former") +
    0.75 * (smoke == "current")
  df <- data.frame(smoke = smoke, age = age, y = rbinom(n, 1, plogis(eta)))
  fit <- estimate_gap(df, "y", "age")
  boot <- replicate(300, {
    rows <- sample.int(n, n, replace = TRUE)
    estimate_gap(df[rows, , drop = FALSE], "y", "age")$gap
  })
  boot_sd <- apply(boot, 1, sd)
  ratios <- fit$gap_se / boot_sd
  expect_true(all(abs(ratios - 1) < 0.10))
})

test_that("Rubin pooling matches the basic three-imputation example", {
  got <- pool_rubin(c(1, 2, 3), rep(1, 3))
  expect_equal(got[["est"]], 2)
  expect_equal(got[["se"]], sqrt(1 + 4 / 3))
  expect_equal(got[["df"]], 6.125)
})

test_that("identical estimates retain their within-imputation uncertainty", {
  got <- pool_rubin(rep(4, 3), rep(0.5, 3))
  expect_equal(got[["est"]], 4)
  expect_equal(got[["se"]], 0.5)
  expect_identical(got[["df"]], Inf)
})

test_that("one-imputation pooling uses the normal interval", {
  got <- pool_rubin(5, 2)
  expect_equal(got[["est"]], 5)
  expect_equal(got[["se"]], 2)
  expect_identical(got[["df"]], Inf)
  expect_equal(got[["lower"]], 5 - qnorm(0.975) * 2)
})

test_that("Rubin pooling agrees with mice pool.scalar", {
  library(mice)
  Q <- c(1.2, 1.5, 0.9, 1.1, 1.4)
  se <- c(0.30, 0.28, 0.35, 0.31, 0.29)
  got <- pool_rubin(Q, se)
  ref <- mice::pool.scalar(Q = Q, U = se^2)
  expect_equal(got[["est"]], ref$qbar)
  expect_equal(got[["se"]]^2, ref$t)
})

test_that("Rubin pooling rejects unequal lengths and negative standard errors", {
  expect_error(pool_rubin(c(1, 2), 1))
  expect_error(pool_rubin(1, -0.1))
})
