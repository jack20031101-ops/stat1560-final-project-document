# helpers_fake_data.R
# Makes small fake NHIS files with the same column names as the real ones.
# Used by the integration test and the full synthetic run. No real data.

#' Write fake Sample Adult and imputed income CSV files
#'
#' @param dir Folder to write adult25.csv and adultinc25.csv into.
#' @param n_strata Number of strata (each has 2 PSUs).
#' @param per_psu Adults per PSU.
#' @param seed Random seed.
#' @param plant If TRUE, plants known problems in rows 1-7 (see below).
#' @return List with the paths and the two data frames, invisibly.
make_fake_raw <- function(dir, n_strata = 5, per_psu = 5, seed = 1, plant = TRUE) {
  set.seed(seed)
  n <- n_strata * 2 * per_psu
  adult <- tibble(
    HHX = sprintf("H%06d", 1:n),
    WTFA_A = round(runif(n, 2000, 20000)),
    PSTRAT = rep(1:n_strata, each = 2 * per_psu),
    PPSU = rep(rep(1:2, each = per_psu), times = n_strata),
    REGION = sample(1:4, n, replace = TRUE),
    AGEP_A = sample(18:85, n, replace = TRUE),
    SEX_A = sample(1:2, n, replace = TRUE),
    HISPALLP_A = sample(1:7, n, replace = TRUE, prob = c(.15, .6, .12, .07, .02, .02, .02)),
    EDUCP_A = sample(1:10, n, replace = TRUE),
    SMKCIGST_A = sample(1:4, n, replace = TRUE, prob = c(.07, .03, .25, .65)),
    PHQCAT_A = 1,
    GADCAT_A = 1
  )
  # Each adult has a latent symptom level; smokers are shifted up. This gives
  # right-skewed totals with roughly 5-20% at or above 10, as in real data.
  shift <- ifelse(adult$SMKCIGST_A %in% 1:2, 0.6, ifelse(adult$SMKCIGST_A == 3, 0.3, 0))
  latent <- plogis(-2 + shift + rnorm(n, 0, 1.2))
  for (i in 1:8) {
    adult[[paste0("PHQ8", i, "_A")]] <- 1 + rbinom(n, 3, latent)
  }
  for (i in 1:7) {
    adult[[paste0("GAD7", i, "_A")]] <- 1 + rbinom(n, 3, latent)
  }

  if (plant) {
    adult$SMKCIGST_A[1] <- 9      # unknown if ever smoked -> dropped
    adult$SMKCIGST_A[2] <- 5      # current status unknown -> dropped
    adult$PHQ83_A[3] <- 7         # refused -> PHQ total NA
    adult$PHQ85_A[4] <- 8         # not ascertained -> PHQ total NA
    adult$PHQ88_A[5] <- 9         # don't know -> PHQ total NA
    adult$AGEP_A[6] <- 97         # refused age -> covariate NA
    adult$GAD72_A[7] <- 8         # not ascertained -> GAD total NA
    adult$SMKCIGST_A[3:7] <- 4    # keep rows 3-7 as valid never smokers
  }

  # 10 imputations; the value encodes the imputation so the join can be checked
  income <- tibble(
    HHX = rep(adult$HHX, times = 10),
    IMPNUM_A = rep(1:10, each = n),
    POVRATTC_A = round(runif(10 * n, 0, 6), 2)
  )

  if (!dir.exists(dir)) {
    dir.create(dir, recursive = TRUE)
  }
  adult_path <- file.path(dir, "adult25.csv")
  income_path <- file.path(dir, "adultinc25.csv")
  write_csv(adult, adult_path)
  write_csv(income, income_path)
  return(invisible(list(adult_path = adult_path, income_path = income_path,
                        adult = adult, income = income)))
}
