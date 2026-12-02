# 02_clean.R
# Step 2: recode smoking, score the PHQ-8 and GAD-7, recode covariates,
# and flag who belongs in each analytic sample.

#' Recode cigarette smoking status
#'
#' @param x Numeric vector of SMKCIGST_A codes.
#' @return Factor with levels Never, Former, Current. Codes 5 (current status
#'   unknown), 9 (unknown if ever smoked), and anything else become NA.
recode_smoking <- function(x) {
  if (!is.numeric(x)) {
    stop("x must be a numeric vector of SMKCIGST_A codes")
  }
  smoke <- case_when(
    x %in% c(1, 2) ~ "Current",
    x == 3 ~ "Former",
    x == 4 ~ "Never",
    TRUE ~ NA_character_
  )
  return(factor(smoke, levels = c("Never", "Former", "Current")))
}

#' Score a symptom scale (PHQ-8 or GAD-7)
#'
#' @description NHIS codes each item 1 (not at all) to 4 (nearly every day).
#'   Items are rescaled to 0-3 and summed. Codes 7 (refused), 8 (not
#'   ascertained), and 9 (don't know) become NA, and any NA item makes the
#'   total NA.
#' @param df Data frame with the item columns.
#' @param items Character vector of item names.
#' @param cutoff Total at or above which symptoms count as elevated.
#' @param prefix Name used for the new columns, e.g. "phq".
#' @return df with two new columns: <prefix>_total and <prefix>_elevated (0/1).
score_scale <- function(df, items, cutoff = 10, prefix = "phq") {
  missing_items <- setdiff(items, names(df))
  if (length(missing_items) > 0) {
    stop("Item columns not found: ", paste(missing_items, collapse = ", "))
  }
  max_score <- 3 * length(items)
  if (!is.numeric(cutoff) | length(cutoff) != 1 | cutoff < 0 | cutoff > max_score) {
    stop("cutoff must be one number between 0 and ", max_score)
  }

  item_scores <- as.data.frame(df[items])
  for (item in items) {
    x <- item_scores[[item]]
    x[!(x %in% 1:4)] <- NA   # 7, 8, 9 (and any other code) become NA
    item_scores[[item]] <- x - 1
  }
  total <- apply(item_scores, 1, sum)   # NA if any item is NA

  df[[paste0(prefix, "_total")]] <- total
  df[[paste0(prefix, "_elevated")]] <- ifelse(total >= cutoff, 1, 0)
  return(df)
}

#' Recode the covariates
#'
#' @param df Sample Adult data with AGEP_A, SEX_A, HISPALLP_A, REGION, EDUCP_A.
#' @return df with factors age_group, sex, race_eth, region, educ.
#'   Refused / not ascertained / don't know codes become NA.
recode_covariates <- function(df) {
  df <- df %>%
    mutate(
      age = ifelse(AGEP_A %in% 18:85, AGEP_A, NA),
      age_group = cut(age, breaks = c(17, 29, 44, 64, Inf),
                      labels = c("18-29", "30-44", "45-64", "65+")),
      sex = factor(case_when(SEX_A == 1 ~ "Male",
                             SEX_A == 2 ~ "Female"),
                   levels = c("Male", "Female")),
      race_eth = factor(case_when(HISPALLP_A == 2 ~ "NH White",
                                  HISPALLP_A == 1 ~ "Hispanic",
                                  HISPALLP_A == 3 ~ "NH Black",
                                  HISPALLP_A == 4 ~ "NH Asian",
                                  HISPALLP_A %in% 5:7 ~ "NH other or multiple"),
                        levels = c("NH White", "Hispanic", "NH Black",
                                   "NH Asian", "NH other or multiple")),
      region = factor(case_when(REGION == 1 ~ "Northeast",
                                REGION == 2 ~ "Midwest",
                                REGION == 3 ~ "South",
                                REGION == 4 ~ "West"),
                      levels = c("Northeast", "Midwest", "South", "West")),
      educ = factor(case_when(EDUCP_A %in% 1:2 ~ "Less than high school",
                              EDUCP_A %in% 3:4 ~ "High school or GED",
                              EDUCP_A %in% 5:7 ~ "Some college",
                              EDUCP_A %in% 8:10 ~ "Bachelor's or higher"),
                    levels = c("Less than high school", "High school or GED",
                               "Some college", "Bachelor's or higher"))
    )
  return(df)
}

#' Count the adults left after each sample restriction
#'
#' @param df Cleaned data.
#' @param prefix "phq" or "gad".
#' @return Tibble with one row per step: step, n, excluded.
count_exclusions <- function(df, prefix) {
  total_col <- paste0(prefix, "_total")
  step1 <- rep(TRUE, nrow(df))
  step2 <- step1 & !is.na(df$smoke)
  step3 <- step2 & !is.na(df[[total_col]])
  step4 <- step3 & !is.na(df$age_group) & !is.na(df$sex) & !is.na(df$race_eth) &
    !is.na(df$region) & !is.na(df$educ)
  n <- c(sum(step1), sum(step2), sum(step3), sum(step4))
  out <- tibble(
    outcome = prefix,
    step = c("All Sample Adults", "Valid smoking status",
             "Complete scale items", "Complete covariates"),
    n = n,
    excluded = c(0, -diff(n))
  )
  return(out)
}

#' Clean the Sample Adult file
#'
#' @description Keeps every adult (the survey design needs the full file) and
#'   adds flags in_phq_sample and in_gad_sample for the analytic samples.
#' @param adult Raw Sample Adult data from load_nhis().
#' @param config Settings from make_config().
#' @return List with data (cleaned full file) and exclusions (counts per step).
clean_nhis <- function(adult, config) {
  df <- adult
  df$smoke <- recode_smoking(df$SMKCIGST_A)
  df <- score_scale(df, config$items$phq, cutoff = config$cutoff, prefix = "phq")
  df <- score_scale(df, config$items$gad, cutoff = config$cutoff, prefix = "gad")
  df <- recode_covariates(df)

  covars_ok <- !is.na(df$age_group) & !is.na(df$sex) & !is.na(df$race_eth) &
    !is.na(df$region) & !is.na(df$educ)
  df$in_phq_sample <- !is.na(df$smoke) & !is.na(df$phq_total) & covars_ok
  df$in_gad_sample <- !is.na(df$smoke) & !is.na(df$gad_total) & covars_ok

  exclusions <- bind_rows(count_exclusions(df, "phq"), count_exclusions(df, "gad"))
  return(list(data = df, exclusions = exclusions))
}
