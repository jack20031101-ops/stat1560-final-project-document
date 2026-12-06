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

**Dec 4–5: Proposal** (done)

- Submit the revised proposal.

**Dec 5–7: Missing-data and estimation functions**

- `01_missing.R`: `score_scale()`, `calibrate_intercept()`,
  `impose_missing()`, `handle_missing()`, `describe_missing()`.
- `02_estimate.R`: `predicted_diff()`, `gap_delta_se()`, `estimate_gap()`,
  `pool_rubin()`.
- Write `testthat` tests for each function, using small data with known
  answers.

**Dec 8–9: Simulation**

The simulation answers one question:

> With missingness like that in the 2025 NHIS (4%) and at higher rates
> (15%, 30%), which method (complete case, prorating, or multiple
> imputation) gives an estimate of the smoking gap I can trust, so that I
> know which estimate to report for the real data?

Each part of "trust" is answered by one measure:

| Question | Measure | What counts as good |
|---|---|---|
| Is the estimate off on average? | Bias, also as a % of the true gap | Within 2 Monte Carlo SEs of 0, or under 10% of the gap |
| Is the 95% CI trustworthy? | Coverage | Near 95%; below about 92% is too low (MC SE ≈ 1.5 points with 200 repetitions) |
| Does keeping more adults make the estimate more precise? | Empirical SE; ratio to the complete-case SE | Prorating or MI has a lower SE than complete case |
| Is the reported SE accurate? | Mean model SE ÷ empirical SE | Close to 1 |
| Overall accuracy | RMSE | Lowest is best |

**Decision rule.** Among the methods with acceptable coverage under MAR at
4%, use the one with the lowest RMSE for the real data. MNAR does not change
the choice; it shows how far off every method can be when its assumption
fails, which is discussed as a limitation.

Steps:

- `03_simulation.R`:
  - `get_truth()`: the true gap in the complete population.
  - `simulate_data()`: draw a sample and impose missingness.
  - `get_metrics()`: record the estimate, the model SE, whether the CI
    covers the truth, and the run time.
  - `missing_sim()`: one simulation, returning one row of results.
  - `summarize_sim()`: compute every measure in the table above, with
    Monte Carlo SEs.
  - `plot_sim()`: plot each measure against the rate, one panel per
    mechanism.
- Run a small grid first (`iter = 1:2`) to check the code and time it,
  then the full grid (3 mechanisms × 3 rates × 200 repetitions) overnight.
- Apply the decision rule to choose the method for the real data.

**Dec 10–11: Real-data analysis**

- `04_real.R`: `add_income()`, `make_design()`, `run_real_analysis()`.
- Estimate the gap with all three methods, using survey weights. Pool over
  the 10 income imputations, and report the method the simulation chose as
  the main result.
- Summary tables (`gt`) and plots (`ggplot2`, `patchwork`).

**Dec 12: Code review**

- Code, tests, and a diagram of the inputs and outputs.

**Dec 13–15: Final submission**

- Revise after the code review.
- Quarto report, README, and presentation.
- Submit by Dec 15, 11:59 pm.

## Software

R 4.6 with `dplyr`, `tidyr`, `ggplot2`, `patchwork`, `gt`, `testthat`,
`mice`, and `survey`.
