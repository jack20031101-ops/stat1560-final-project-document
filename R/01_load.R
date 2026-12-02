# 01_load.R
# Step 1: read the two raw NHIS files.

#' Download the 2025 NHIS files (run once)
#'
#' @description Downloads and unzips the Sample Adult file and the imputed
#'   income file from the NCHS website into dest_dir.
#' @param dest_dir Folder for the raw data (kept out of Git).
#' @return The paths of the unzipped files, invisibly.
download_nhis <- function(dest_dir = "data/raw") {
  base_url <- "https://ftp.cdc.gov/pub/Health_Statistics/NCHS/Datasets/NHIS/2025/"
  zips <- c("adult25csv.zip", "adultinc25csv.zip")
  if (!dir.exists(dest_dir)) {
    dir.create(dest_dir, recursive = TRUE)
  }
  for (z in zips) {
    zip_path <- file.path(dest_dir, z)
    download.file(paste0(base_url, z), zip_path, mode = "wb")
    unzip(zip_path, exdir = dest_dir)
  }
  return(invisible(list.files(dest_dir, pattern = "\\.csv$", full.names = TRUE)))
}

#' Load the Sample Adult and imputed income files
#'
#' @description Reads only the columns the project needs. HHX is read as text
#'   because it is a household ID, not a number.
#' @param path_adult Path to adult25.csv.
#' @param path_income Path to adultinc25.csv.
#' @return A list with two data frames: adult and income.
load_nhis <- function(path_adult, path_income) {
  if (!file.exists(path_adult)) {
    stop("Sample Adult file not found: ", path_adult,
         ". Run download_nhis() or see the README.")
  }
  if (!file.exists(path_income)) {
    stop("Imputed income file not found: ", path_income,
         ". Run download_nhis() or see the README.")
  }

  adult_cols <- c("HHX", "WTFA_A", "PSTRAT", "PPSU", "REGION",
                  "AGEP_A", "SEX_A", "HISPALLP_A", "EDUCP_A",
                  "SMKCIGST_A", "PHQCAT_A", "GADCAT_A",
                  paste0("PHQ8", 1:8, "_A"), paste0("GAD7", 1:7, "_A"))
  income_cols <- c("HHX", "IMPNUM_A", "POVRATTC_A")

  adult <- read_csv(path_adult,
                    col_select = any_of(adult_cols),
                    col_types = cols(HHX = col_character(), .default = col_double()),
                    show_col_types = FALSE)
  income <- read_csv(path_income,
                     col_select = any_of(income_cols),
                     col_types = cols(HHX = col_character(), .default = col_double()),
                     show_col_types = FALSE)

  missing_adult <- setdiff(adult_cols, names(adult))
  if (length(missing_adult) > 0) {
    stop("Sample Adult file is missing: ", paste(missing_adult, collapse = ", "))
  }
  missing_income <- setdiff(income_cols, names(income))
  if (length(missing_income) > 0) {
    stop("Income file is missing: ", paste(missing_income, collapse = ", "))
  }

  return(list(adult = adult, income = income))
}
