# Table S1. Model performance for all 35 models.
# Inputs: Saved soil water, plant and root models from scripts/models/.
# Run from the project root in a fresh R session or use run_all.R.

source("scripts/setup.R", local = TRUE)

library(lme4)

# List the fitted models in the same order as in the paper.
source("scripts/functions/model_index.R", local = TRUE)
source("scripts/functions/model_metrics.R", local = TRUE)

# Each saved model contributes exactly one row to Table S1.
results <- lapply(seq_len(nrow(jobs)), function(i) extract_one(jobs[i, ]))
metrics <- bind_rows(results)
stopifnot(nrow(metrics) == 35L, !anyDuplicated(metrics$model))

# Save the unrounded results for further analysis and the formatted table for reading.
supplement_dir <- file.path(build, "si/tables")
write_csv(metrics, file.path(supplement_dir, "model_metrics.csv"), na = "")
source("scripts/functions/table_layout.R", local = TRUE)

# This second CSV shows the same columns and units as the printed table.
overview |>
  select(species, response_label, n, R2_marginal, R2_conditional, rmse_fixed, rmse_all, units) |>
  write_csv(file.path(supplement_dir, "table_s1.csv"))
