# 00_config.R
# Settings shared by every script. Change values here, not inside functions.

#' Make the project settings
#'
#' @description Returns a list with file paths, item names, cutoffs, and the
#'   number of imputations and bootstrap replicates.
#' @param adult_csv Path to the 2025 NHIS Sample Adult CSV file.
#' @param income_csv Path to the 2025 NHIS Sample Adult imputed income CSV file.
#' @param output_dir Folder where tables, figures, and results are saved.
#' @param n_reps Number of bootstrap replicate weights (proposal: 200).
#' @param n_imp Number of income imputations to use (NHIS provides 10).
#' @param sens_cutoffs Cutoffs used in the sensitivity analysis.
#' @return A named list of settings.
make_config <- function(adult_csv = "data/raw/adult25.csv",
                        income_csv = "data/raw/adultinc25.csv",
                        output_dir = "output",
                        n_reps = 200,
                        n_imp = 10,
                        sens_cutoffs = c(5, 10, 15, 20)) {
  config <- list(
    adult_csv = adult_csv,
    income_csv = income_csv,
    output_dir = output_dir,
    # PHQ-8 items PHQ81_A ... PHQ88_A and GAD-7 items GAD71_A ... GAD77_A
    items = list(
      phq = paste0("PHQ8", 1:8, "_A"),
      gad = paste0("GAD7", 1:7, "_A")
    ),
    cutoff = 10,
    sens_cutoffs = sens_cutoffs,
    covariates = c("age_group", "sex", "race_eth", "region", "educ", "pov_group"),
    n_imp = n_imp,
    n_reps = n_reps,
    seed = 1560
  )
  return(config)
}
