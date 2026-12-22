# Figure 5. Changes in shoot growth and quantum yield.
# Inputs: Run scripts/models/03_plants.R first.
# Run from the project root in a fresh R session or use run_all.R.

source("scripts/setup.R", local = TRUE)

source("scripts/functions/temporal.R", local = TRUE)

# Plot three direct effects at each of the 53 species and response dates.
fig5 <- draw_temporal(
  direct, response_labels, direct_labels, STUDY_EFFECT_COLOURS, 159L,
  drought_y = -2, y_breaks = c(-2, -1, 0, 1)
)
ggsave(
  file.path(build, "main/fig5_temporal_effects.pdf"), fig5,
  device = pdf_device, width = 158, height = 150, units = "mm", bg = "white"
)
