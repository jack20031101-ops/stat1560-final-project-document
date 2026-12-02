# Smoking Status and Depressive and Anxiety Symptoms in the 2025 NHIS

STAT 1560 final project · Jack Fei

## Purpose

Among U.S. adults in 2025, how much more common are elevated depressive
(PHQ-8 ≥ 10) and anxiety (GAD-7 ≥ 10) symptoms among adults who currently smoke
or formerly smoked than among adults who never smoked, and how much of that gap
remains after accounting for age, sex, race and ethnicity, region, education,
and income?

The project is a tested R pipeline: raw NHIS files go in; weighted prevalence,
adjusted gaps in percentage points with bootstrap standard errors, sensitivity
results, tables, and figures come out.

## File structure

```
stat1560-final-project/
├── stat1560-final-project.Rproj   open this in RStudio
├── run_pipeline.R                 runs every step in order
├── report.qmd                     Quarto report built from output/
├── R/
│   ├── 00_config.R                settings (paths, cutoffs, replicates)
│   ├── 01_load.R                  download_nhis(), load_nhis()
│   ├── 02_clean.R                 recode_smoking(), score_scale(), clean_nhis()
│   ├── 03_impute.R                add_income(), make_design(), make_rep_design()
│   ├── 04_analyze.R               weighted_prev(), predicted_diff(), diff_with_se(), pool_rubin()
│   ├── 05_sensitivity.R           run_sensitivity()
│   ├── 06_report.R                make_tables(), make_figures(), save_outputs()
│   └── pipeline.R                 run_pipeline(), source_project()
├── tests/
│   ├── run_all_checks.R           runs every check below
│   ├── test_unit.R                unit checks (testthat)
│   ├── test_integration.R         data-prep integration test + full synthetic run
│   ├── simulation_check.R         known-answer simulation
│   ├── check_real_data.R          checks on the real NHIS files
│   └── helpers_fake_data.R        writes fake NHIS-format files
├── data/raw/                      NHIS files go here (not in Git)
└── output/                        tables, figures, results.rds (not in Git)
```

Each step passes one named object to the next:

| Step | Script | Input → output |
|---|---|---|
| 1 | `01_load.R` | file paths → `raw` (list of `adult`, `income`) |
| 2 | `02_clean.R` | `raw$adult` → `clean` (full file with recodes, sample flags, exclusion counts) |
| 3 | `03_impute.R` | `clean$data` → survey design and bootstrap replicate design |
| 4 | `04_analyze.R` | designs + income → `results` (prevalence, models, pooled differences) |
| 5 | `05_sensitivity.R` | designs + income → `sens` (cutoffs 5, 10, 15, 20) |
| 6 | `06_report.R` | `results`, `sens` → tables, figures, `output/results.rds` |

## How to run it

**1. Packages.** In RStudio, run once:

```r
install.packages(c("dplyr", "readr", "ggplot2", "survey", "testthat", "gt"))
```

**2. Data (once).** The data are not in this repository. Open
`stat1560-final-project.Rproj`, then run:

```r
source("R/01_load.R")
download_nhis("data/raw")
```

This downloads `adult25csv.zip` and `adultinc25csv.zip` from the
[NCHS 2025 NHIS page](https://www.cdc.gov/nchs/nhis/documentation/2025-nhis.html)
and unzips `adult25.csv` and `adultinc25.csv` into `data/raw/`. You can also
download them by hand and put the two CSV files there.

**3. Run the pipeline.** Open `run_pipeline.R` and click **Source**. With 200
bootstrap replicates this takes about 15 minutes. For a quick try first, use
`config <- make_config(n_reps = 20)`.

**4. Build the report.** Open `report.qmd` and click **Render**.

## Short demo

```r
source("R/pipeline.R")
source_project(".")

# Score a PHQ-8 response: all items "several days" (code 2) -> total 8, not elevated
df <- as.data.frame(matrix(2, nrow = 1, ncol = 8))
names(df) <- paste0("PHQ8", 1:8, "_A")
score_scale(df, names(df), cutoff = 10, prefix = "phq")

# Pool 3 imputation estimates with Rubin's rules
pool_rubin(est = c(1, 2, 3), se = c(1, 1, 1))
```

## Checks and what they verify

Run all checks with `source("tests/run_all_checks.R")` (about 1 minute;
set `quick <- FALSE` first for the full 200-simulation check, about 4 minutes).

| Check | What it verifies |
|---|---|
| Unit checks (`test_unit.R`) | `score_scale()` gives 0 and 24 for all-1 and all-4 items, NA for codes 7/8/9 or a missing item, and puts totals 9 and 10 on either side of the cutoff; `recode_smoking()` maps every code; `pool_rubin()` returns the input for identical estimates and matches a 3-imputation hand calculation; `predicted_diff()` and `weighted_prev()` match hand calculations; bad inputs give clear errors. |
| Integration test of data preparation (`test_integration.R`) | A 50-row fake file with planted problems goes through load → clean → add income; the rows dropped at each step are exactly as planted, and each adult gets the right imputed income with no duplicates. |
| Full synthetic run (`test_integration.R`) | `run_pipeline()` runs end to end on 1,500 fake adults and writes every table, figure, and `results.rds` with the expected structure. |
| Known-answer simulation (`simulation_check.R`) | On simulated data with a planted 8-point current–never gap, the mean estimate is close to 8, the bootstrap SE is close to the true spread of the estimates, and about 95% of CIs cover 8. Checks estimation and SEs only. |
| Real-data checks (`check_real_data.R`) | With the real files: sample sizes 24,215 → 23,539 → 23,320 (depression) and 23,378 (anxiety); unweighted mean PHQ-8 of 2.46 / 3.14 / 4.12 matches earlier Stata results; `weighted_prev()` equals a hand-weighted mean; the elevated flag agrees with NCHS's `PHQCAT_A`. |

## Methods in brief

- Survey design: `svydesign(ids = ~PPSU, strata = ~PSTRAT, weights = ~WTFA_A, nest = TRUE)`
  on the full Sample Adult file; analytic samples chosen with `subset()`.
- Income: for each imputation *m*, keep `IMPNUM_A == m` and join by `HHX`.
- Models: `svyglm(family = quasibinomial())`; Model 1 smoking only, Model 2 adds covariates.
- Estimand: predicted prevalence differences (current − never, former − never) in
  percentage points, from `predicted_diff()`.
- SEs: 200 bootstrap replicate weights (`as.svrepdesign(type = "bootstrap")`);
  `withReplicates()` refits the model and reruns `predicted_diff()` with each
  replicate's weights.
- Pooling: Rubin's rules over 10 imputations, Barnard–Rubin degrees of freedom.

Data source: National Center for Health Statistics, 2025 National Health
Interview Survey public-use files.
