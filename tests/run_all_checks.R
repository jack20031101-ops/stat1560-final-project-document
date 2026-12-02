# run_all_checks.R
# Run from the project folder: source("tests/run_all_checks.R")
# Set quick <- FALSE before sourcing for the full 200-simulation check.

library(testthat)
source("R/pipeline.R")
source_project(".")
source("tests/helpers_fake_data.R")
source("tests/simulation_check.R")
source("tests/check_real_data.R")

if (!exists("quick")) {
  quick <- TRUE
}

cat("\n== 1. Unit checks ==\n")
test_file("tests/test_unit.R", reporter = "summary")

cat("\n== 2. Integration test of data preparation + full synthetic run ==\n")
test_file("tests/test_integration.R", reporter = "summary")

cat("\n== 3. Known-answer check of the estimation step ==\n")
if (quick) {
  sim <- run_simulation_check(n_sims = 50, n_reps = 50)
} else {
  sim <- run_simulation_check(n_sims = 200, n_reps = 100)
}
print(sim$summary)
cat("Expect: mean_estimate close to 8, mean_se close to sd_of_estimates,",
    "coverage close to 0.95\n")

cat("\n== 4. Real-data checks ==\n")
config <- make_config()
if (file.exists(config$adult_csv) & file.exists(config$income_csv)) {
  real <- check_real_data(config)
  print(real, n = Inf)
} else {
  cat("Skipped: real NHIS files not found in data/raw/ (see README).\n")
}
