# pipeline.R
# Connects the six steps. Each step passes one named object to the next.

#' Run the full pipeline
#'
#' @param config Settings from make_config().
#' @return List with raw, clean, results, sens, tables (invisibly).
run_pipeline <- function(config) {
  message("Step 1: loading data")
  raw <- load_nhis(config$adult_csv, config$income_csv)

  message("Step 2: cleaning")
  clean <- clean_nhis(raw$adult, config)

  message("Steps 3-4: survey design, imputations, models, bootstrap SEs")
  results <- run_main_analysis(clean$data, raw$income, config)

  message("Step 5: sensitivity analysis")
  sens <- run_sensitivity(results$design, results$rep_design, raw$income,
                          config$sens_cutoffs, c("phq", "gad"), config)

  message("Step 6: tables and figures")
  tables <- make_tables(results, sens, clean$exclusions)
  figures <- make_figures(tables)
  save_outputs(tables, figures, results, config$output_dir)

  message("Done. Outputs are in ", config$output_dir)
  return(invisible(list(raw = raw, clean = clean, results = results,
                        sens = sens, tables = tables)))
}

#' Load packages and every project script
#'
#' @param root Project folder (the folder with run_pipeline.R).
#' @return NULL, invisibly.
source_project <- function(root = ".") {
  library(dplyr)
  library(readr)
  library(ggplot2)
  library(survey)
  scripts <- c("00_config.R", "01_load.R", "02_clean.R", "03_impute.R",
               "04_analyze.R", "05_sensitivity.R", "06_report.R")
  for (s in scripts) {
    source(file.path(root, "R", s))
  }
  return(invisible(NULL))
}
