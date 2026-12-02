# 03_impute.R
# Step 3: add one imputed income value at a time and build the survey design.

#' Add one income imputation to the adult data
#'
#' @description Keeps the rows of the income file for imputation m, joins
#'   them to the adults by HHX, and checks that no adult is lost or duplicated.
#' @param df Cleaned full Sample Adult data (one row per adult).
#' @param income Income file from load_nhis() with HHX, IMPNUM_A, POVRATTC_A.
#' @param m Imputation number (1 to 10).
#' @return df with POVRATTC_A and the factor pov_group for imputation m.
add_income <- function(df, income, m) {
  if (!(m %in% income$IMPNUM_A)) {
    stop("Imputation ", m, " is not in the income file")
  }
  inc_m <- income %>%
    filter(IMPNUM_A == m) %>%
    select(HHX, POVRATTC_A)
  if (any(duplicated(inc_m$HHX))) {
    stop("Income file has more than one row per HHX for imputation ", m)
  }

  out <- df %>%
    select(-any_of(c("POVRATTC_A", "pov_group"))) %>%
    left_join(inc_m, by = "HHX")

  if (nrow(out) != nrow(df) | any(duplicated(out$HHX))) {
    stop("Joining imputation ", m, " changed the number of adults")
  }
  if (any(is.na(out$POVRATTC_A))) {
    stop("Some adults have no income value in imputation ", m)
  }

  out$pov_group <- cut(out$POVRATTC_A, breaks = c(-Inf, 1, 2, 4, Inf), right = FALSE,
                       labels = c("Below 1.00", "1.00-1.99", "2.00-3.99", "4.00 or more"))
  return(out)
}

#' Build the NHIS survey design for the full Sample Adult file
#'
#' @description Uses the weight, strata, and PSU variables as NCHS recommends.
#'   Build it on the FULL file, then choose an analytic sample with subset().
#' @param df Full Sample Adult data.
#' @return A survey design object.
make_design <- function(df) {
  needed <- c("WTFA_A", "PSTRAT", "PPSU")
  if (!all(needed %in% names(df))) {
    stop("Data must contain WTFA_A, PSTRAT, and PPSU")
  }
  design <- svydesign(ids = ~PPSU, strata = ~PSTRAT, weights = ~WTFA_A,
                      nest = TRUE, data = df)
  return(design)
}

#' Turn a design into bootstrap replicate weights
#'
#' @description Resamples PSUs within strata n_reps times. The same replicate
#'   weights are reused for every income imputation, because income does not
#'   change the sampling design.
#' @param design Survey design from make_design().
#' @param n_reps Number of bootstrap replicates.
#' @param seed Random seed so the replicates can be reproduced.
#' @return A replicate-weight design.
make_rep_design <- function(design, n_reps = 200, seed = 1560) {
  set.seed(seed)
  rep_design <- as.svrepdesign(design, type = "bootstrap", replicates = n_reps)
  return(rep_design)
}

#' Put one income imputation into a design
#'
#' @param design A survey design or replicate design built on the full file.
#' @param income Income file.
#' @param m Imputation number.
#' @return The same design with pov_group for imputation m.
design_with_income <- function(design, income, m) {
  new_vars <- add_income(design$variables, income, m)
  if (!identical(new_vars$HHX, design$variables$HHX)) {
    stop("Row order changed when adding income")
  }
  design$variables <- new_vars
  return(design)
}
