# Figure S5. Observed height and diameter.
# Inputs: Run scripts/01_prepare.R first.
# Run from the project root in a fresh R session or use run_all.R.

source("scripts/setup.R", local = TRUE)

source("scripts/functions/plant_series.R", local = TRUE)

# Save the means and standard errors used to draw each line.
write_csv(s5_time, file.path(data_dir, "s5_native_growth.csv"))

save_figure(native_trajectory(s5_time, growth_order, STUDY_X_LIMITS), 5L, 186)
