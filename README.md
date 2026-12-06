# Smoking Status, Depressive Symptoms, and Missing Data in the 2025 NHIS

STAT 1560 final project (Fall 2026) · Jack Fei · Individual project

## Question

Among U.S. adults in 2025, how much more common are elevated depressive
symptoms (PHQ-8 ≥ 10) among current and former smokers than among never
smokers, in percentage points, after adjusting for age, sex, race and
ethnicity, region, education, and income?

How sensitive is that gap to the way incomplete records are handled
(complete case, prorated scores, or multiple imputation), and which method
recovers the true gap when data are missing completely at random (MCAR), at
random (MAR), or not at random (MNAR)?

## Approach

1. **Simulation study.** This follows the four steps of the textbook's
   simulation case study (Ch. 19). Samples of 2,000 adults are drawn from
   the complete records. Break-offs and skipped PHQ-8 items are then imposed
   under MCAR, MAR, and MNAR at 4%, 15%, and 30%, giving 9 settings × 200
   repetitions. Each method's estimate of the gap is compared with the
   truth on bias, empirical SE, RMSE, and 95% CI coverage.
2. **Real-data analysis.** The three methods are applied to the 2025 NHIS
   with survey weights (`survey::svyglm`). Results are pooled over the 10
   income imputations with Rubin's rules.

## Repository structure

The table shows the planned structure. Files are added as each step on the
timeline is finished.

| Path | Contents | Status |
|---|---|---|
| `proposal_v2.qmd`, `proposal_v2.pdf` | Revised proposal | Done |
| `R/01_missing.R` | Describe, impose, and handle missing data | Planned |
| `R/02_estimate.R` | Adjusted gap, delta-method SE, Rubin's rules | Planned |
| `R/03_simulation.R` | Simulation functions (Ch. 19 structure) | Planned |
| `R/04_real.R` | Survey-weighted real-data analysis | Planned |
| `tests/` | `testthat` tests for every function | Planned |
| `results/` | Simulation and real-data results (CSV) | Planned |

## Data

The data are public but large, so they are not stored in this repository.
Download the 2025 NHIS files from the
[CDC NHIS 2025 page](https://www.cdc.gov/nchs/nhis/documentation/2025-nhis.html),
or directly from:

- Sample Adult file: <https://ftp.cdc.gov/pub/Health_Statistics/NCHS/Datasets/NHIS/2025/adult25csv.zip>
- Adult Income file: <https://ftp.cdc.gov/pub/Health_Statistics/NCHS/Datasets/NHIS/2025/adultinc25csv.zip>

Unzip both files into `data/raw/`.

## Timeline

| Dates | Work | Status |
|---|---|---|
| Dec 4–5 | Revised proposal | Done |
| Dec 5–7 | `01_missing.R`, `02_estimate.R`, and tests | |
| Dec 8–9 | `03_simulation.R`; small test run; full run | |
| Dec 10–11 | `04_real.R`; tables and plots | |
| Dec 12 | Code review | |
| Dec 13–15 | Report, presentation, final submission | |

## Software

R 4.6 with `dplyr`, `tidyr`, `ggplot2`, `patchwork`, `gt`, `testthat`,
`mice`, and `survey`.

## AI use

Claude helped with planning, writing, and code review. Codex wrote some
routine code and tests to my specifications. I checked every line of that
code and ran it.
