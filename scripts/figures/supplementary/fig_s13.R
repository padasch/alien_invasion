# Figure S13. Interactions for growth and quantum yield.
# Inputs: Run scripts/models/03_plants.R first.
# Run from the project root in a fresh R session or use run_all.R.

source("scripts/setup.R", local = TRUE)

source("scripts/functions/temporal.R", local = TRUE)

# Use the same growth and quantum-yield dates as Fig. 5, with four interactions each.
fig_s13 <- draw_temporal(interactions, response_labels, interaction_labels, interaction_colours, 212L)

ggsave(
  file.path(build, "si", "fig_s13.pdf"), fig_s13,
  device = pdf_device, width = 169.5, height = 185, units = "mm", bg = "white"
)
