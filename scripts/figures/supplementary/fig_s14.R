# Figure S14. Interactions for physiology and green canopy.
# Inputs: Run scripts/models/03_plants.R first.
# Run from the project root in a fresh R session or use run_all.R.

source("scripts/setup.R", local = TRUE)

source("scripts/functions/temporal.R", local = TRUE)

# Use the same dates as Fig. S12 and select the four interactions for each date.
fig_s14 <- draw_temporal(
  filter(physiology, kind != "average"), physiology_labels,
  interaction_labels, interaction_colours, 236L
)
ggsave(
  file.path(build, "si", "fig_s14.pdf"), fig_s14,
  device = pdf_device, width = 169.5, height = 185, units = "mm", bg = "white"
)
