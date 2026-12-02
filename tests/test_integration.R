# test_integration.R
# 1) Integration test of data preparation (load -> clean -> add income)
#    on a 50-row fake file with planted problems.
# 2) Full-pipeline run on synthetic data: checks that every output is made.

test_that("data preparation: rows dropped at each step and income join", {
  dir <- file.path(tempdir(), "fake_prep")
  fake <- make_fake_raw(dir, n_strata = 5, per_psu = 5, seed = 1, plant = TRUE)
  config <- make_config(adult_csv = fake$adult_path, income_csv = fake$income_path)

  raw <- load_nhis(config$adult_csv, config$income_csv)
  expect_equal(nrow(raw$adult), 50)
  expect_equal(nrow(raw$income), 500)

  clean <- clean_nhis(raw$adult, config)
  phq <- clean$exclusions[clean$exclusions$outcome == "phq", ]
  gad <- clean$exclusions[clean$exclusions$outcome == "gad", ]
  # PHQ: 2 bad smoking codes, 3 rows with 7/8/9 items, 1 refused age
  expect_equal(phq$n, c(50, 48, 45, 44))
  # GAD: 2 bad smoking codes, 1 row with code 8, 1 refused age
  expect_equal(gad$n, c(50, 48, 47, 46))
  expect_equal(sum(clean$data$in_phq_sample), 44)

  # Each adult gets the right imputed income, with no duplicated adults
  for (m in c(1, 7, 10)) {
    with_inc <- add_income(clean$data, raw$income, m)
    expect_equal(nrow(with_inc), 50)
    expect_false(any(duplicated(with_inc$HHX)))
    truth <- raw$income[raw$income$IMPNUM_A == m, ]
    expect_equal(with_inc$POVRATTC_A, truth$POVRATTC_A[match(with_inc$HHX, truth$HHX)])
  }
})

test_that("full pipeline runs on synthetic data and writes every output", {
  dir <- file.path(tempdir(), "fake_full")
  fake <- make_fake_raw(dir, n_strata = 15, per_psu = 50, seed = 2, plant = TRUE)
  out_dir <- file.path(dir, "output")
  config <- make_config(adult_csv = fake$adult_path, income_csv = fake$income_path,
                        output_dir = out_dir, n_reps = 10, sens_cutoffs = c(5, 10))

  out <- suppressMessages(run_pipeline(config))

  expected <- c(paste0("table_", c("exclusions", "prevalence", "differences",
                                   "odds_ratios", "sensitivity"), ".csv"),
                paste0("figure_", c("prevalence", "differences", "sensitivity"), ".png"),
                "results.rds")
  expect_true(all(file.exists(file.path(out_dir, expected))))

  # Expected structure of the main tables
  expect_equal(nrow(out$tables$prevalence), 6)        # 3 groups x 2 outcomes
  expect_equal(nrow(out$tables$differences), 8)       # 2 contrasts x 2 models x 2 outcomes
  expect_equal(nrow(out$tables$sensitivity), 16)      # 2 cutoffs x 2 outcomes x 2 models x 2
  expect_equal(nrow(out$results$phq$adjusted_by_imp), 20)  # 2 contrasts x 10 imputations
  expect_true(all(out$tables$prevalence$lower <= out$tables$prevalence$prevalence))
  expect_true(all(out$tables$differences$se > 0))
})
