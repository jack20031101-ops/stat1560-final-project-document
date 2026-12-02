# 06_report.R
# Step 6: turn results into tables and figures, and save them to output/.

#' Label outcomes and contrasts for tables and figures
#'
#' @param x Character vector of codes such as "phq" or "current_vs_never".
#' @return Character vector of readable labels.
nice_label <- function(x) {
  out <- case_when(
    x == "phq" ~ "Depressive symptoms (PHQ-8)",
    x == "gad" ~ "Anxiety symptoms (GAD-7)",
    x == "current_vs_never" ~ "Current vs. never",
    x == "former_vs_never" ~ "Former vs. never",
    TRUE ~ x
  )
  return(out)
}

#' Build the result tables
#'
#' @param results Output of run_main_analysis().
#' @param sens Output of run_sensitivity().
#' @param exclusions Exclusion counts from clean_nhis().
#' @return List of tibbles: exclusions, prevalence, differences, odds_ratios,
#'   sensitivity.
make_tables <- function(results, sens, exclusions) {
  prev_list <- list()
  diff_list <- list()
  or_list <- list()
  for (prefix in c("phq", "gad")) {
    r <- results[[prefix]]
    prev_list[[prefix]] <- r$prevalence %>%
      mutate(outcome = nice_label(prefix), .before = 1)
    diff_list[[prefix]] <- bind_rows(
      r$unadjusted %>% mutate(model = "Model 1 (unadjusted)"),
      r$adjusted %>% select(contrast, estimate, se, lower, upper) %>%
        mutate(model = "Model 2 (adjusted, pooled over imputations)")
    ) %>%
      mutate(outcome = nice_label(prefix), contrast = nice_label(contrast), .before = 1)
    or_list[[prefix]] <- r$or_model2 %>%
      mutate(outcome = nice_label(prefix),
             odds_ratio = exp(estimate), or_lower = exp(lower), or_upper = exp(upper)) %>%
      select(outcome, term, odds_ratio, or_lower, or_upper)
  }

  tables <- list(
    exclusions = exclusions %>% mutate(outcome = nice_label(outcome)),
    prevalence = bind_rows(prev_list),
    differences = bind_rows(diff_list),
    odds_ratios = bind_rows(or_list),
    sensitivity = sens %>%
      mutate(outcome = nice_label(outcome), contrast = nice_label(contrast)) %>%
      select(outcome, cutoff, overall_prev, model, contrast, estimate, lower, upper)
  )
  return(tables)
}

#' Build the figures
#'
#' @param tables Output of make_tables().
#' @return List of ggplot objects: prevalence, differences, sensitivity.
make_figures <- function(tables) {
  # Show depression (primary outcome) before anxiety in every figure
  outcome_order <- c("Depressive symptoms (PHQ-8)", "Anxiety symptoms (GAD-7)")
  for (name in c("prevalence", "differences", "sensitivity")) {
    tables[[name]]$outcome <- factor(tables[[name]]$outcome, levels = outcome_order)
  }

  fig_prev <- ggplot(tables$prevalence, aes(x = smoke, y = prevalence)) +
    geom_col(fill = "grey70", width = 0.6) +
    geom_errorbar(aes(ymin = lower, ymax = upper), width = 0.15) +
    facet_wrap(~outcome) +
    labs(x = "Cigarette smoking status", y = "Weighted prevalence (%)",
         title = "Elevated symptoms (score 10 or higher) by smoking status",
         caption = "Error bars: design-based 95% CIs. Source: 2025 NHIS.") +
    theme_bw()

  fig_diff <- ggplot(tables$differences,
                     aes(x = estimate, y = contrast, shape = model)) +
    geom_vline(xintercept = 0, linetype = "dashed") +
    geom_point(position = position_dodge(width = 0.5), size = 2) +
    geom_errorbar(aes(xmin = lower, xmax = upper),
                  position = position_dodge(width = 0.5), width = 0.2) +
    facet_wrap(~outcome) +
    labs(x = "Difference in predicted prevalence (percentage points)", y = NULL,
         shape = NULL,
         title = "Gap relative to adults who never smoked, before and after adjustment") +
    theme_bw() +
    theme(legend.position = "bottom")

  fig_sens <- ggplot(tables$sensitivity %>% filter(contrast == "Current vs. never"),
                     aes(x = factor(cutoff), y = estimate, shape = model)) +
    geom_hline(yintercept = 0, linetype = "dashed") +
    geom_point(position = position_dodge(width = 0.4), size = 2) +
    geom_errorbar(aes(ymin = lower, ymax = upper),
                  position = position_dodge(width = 0.4), width = 0.2) +
    facet_wrap(~outcome) +
    labs(x = "Cutoff for elevated symptoms", y = "Current vs. never (percentage points)",
         shape = NULL, title = "Sensitivity of the current-never gap to the cutoff",
         caption = "Imputation 1 only.") +
    theme_bw() +
    theme(legend.position = "bottom")

  return(list(prevalence = fig_prev, differences = fig_diff, sensitivity = fig_sens))
}

#' Save tables, figures, and the full results
#'
#' @param tables Output of make_tables().
#' @param figures Output of make_figures().
#' @param results Output of run_main_analysis() (designs are dropped to save space).
#' @param output_dir Folder to write into.
#' @return The paths of the saved files, invisibly.
save_outputs <- function(tables, figures, results, output_dir) {
  if (!dir.exists(output_dir)) {
    dir.create(output_dir, recursive = TRUE)
  }
  paths <- c()
  for (name in names(tables)) {
    p <- file.path(output_dir, paste0("table_", name, ".csv"))
    write_csv(tables[[name]], p)
    paths <- c(paths, p)
  }
  for (name in names(figures)) {
    p <- file.path(output_dir, paste0("figure_", name, ".png"))
    ggsave(p, figures[[name]], width = 8, height = 4.5, dpi = 200)
    paths <- c(paths, p)
  }
  results$design <- NULL
  results$rep_design <- NULL
  p <- file.path(output_dir, "results.rds")
  saveRDS(list(results = results, tables = tables), p)
  paths <- c(paths, p)
  return(invisible(paths))
}
