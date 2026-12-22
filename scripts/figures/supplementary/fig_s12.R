# Figure S12. Physiological responses through time.
# Inputs: Run scripts/models/03_plants.R first.
# Run from the project root in a fresh R session or use run_all.R.

source("scripts/setup.R", local = TRUE)

source("scripts/functions/temporal.R", local = TRUE)

# Plot three direct effects for each measurement. Oak has no autumn canopy scores.
fig_s12 <- draw_temporal(
  filter(physiology, kind == "average"), physiology_labels,
  direct_labels, STUDY_EFFECT_COLOURS, 177L
)
ggsave(
  file.path(build, "si", "fig_s12.pdf"), fig_s12,
  device = pdf_device, width = 169.5, height = 185, units = "mm", bg = "white"
)
