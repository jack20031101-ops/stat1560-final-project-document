# check_real_data.R
# Real-data checks. Run AFTER run_pipeline.R, with `out` in the workspace,
# or this file will run the cleaning step itself. Needs the real NHIS files.

#' Checks on the real 2025 NHIS data
#'
#' @param config Settings from make_config().
#' @return Tibble of checks with expected value, observed value, and pass/fail.
check_real_data <- function(config) {
  raw <- load_nhis(config$adult_csv, config$income_csv)
  clean <- clean_nhis(raw$adult, config)
  df <- clean$data
  phq <- clean$exclusions[clean$exclusions$outcome == "phq", ]
  gad <- clean$exclusions[clean$exclusions$outcome == "gad", ]

  # Unweighted mean PHQ-8 in the depression sample before covariate exclusions
  dep <- df[!is.na(df$smoke) & !is.na(df$phq_total), ]
  means <- tapply(dep$phq_total, dep$smoke, mean)

  # Our weighted_prev() point estimates vs. a hand-weighted mean
  design <- make_design(add_income(df, raw$income, 1))
  sub <- subset_sample(design, "in_phq_sample")
  prev <- weighted_prev(sub, "phq_elevated")
  s <- df[df$in_phq_sample, ]
  hand <- c()
  for (g in c("Never", "Former", "Current")) {
    rows <- s$smoke == g
    hand[g] <- 100 * sum(s$WTFA_A[rows] * s$phq_elevated[rows]) / sum(s$WTFA_A[rows])
  }

  # Our elevated flag vs. the NCHS PHQ-8 category (3 = moderate, 4 = severe)
  both <- dep[dep$PHQCAT_A %in% 1:4, ]
  agree <- mean(both$phq_elevated == ifelse(both$PHQCAT_A %in% 3:4, 1, 0))

  checks <- tibble(
    check = c("Sample Adults", "Valid smoking status", "Depression sample (complete PHQ-8)",
              "Anxiety sample (complete GAD-7)",
              "Mean PHQ-8, never", "Mean PHQ-8, former", "Mean PHQ-8, current",
              "Max |weighted_prev - hand calculation|",
              "Agreement with NCHS PHQCAT_A (share of adults)"),
    expected = c(24215, 23539, 23320, 23378, 2.46, 3.14, 4.12, 0, 1),
    observed = c(phq$n[1], phq$n[2], phq$n[3], gad$n[3],
                 round(means[["Never"]], 2), round(means[["Former"]], 2),
                 round(means[["Current"]], 2),
                 max(abs(prev$prevalence - hand)), round(agree, 4))
  )
  checks$pass <- abs(checks$observed - checks$expected) < 1e-6
  return(checks)
}
