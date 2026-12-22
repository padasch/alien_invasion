# Figure S10. Spring phenology in beech and oak.
# Inputs: Run scripts/01_prepare.R first.
# Run from the project root in a fresh R session or use run_all.R.

source("scripts/setup.R", local = TRUE)

source("scripts/functions/plant_series.R", local = TRUE)

write_csv(s10_spring, file.path(data_dir, "s10_native_phenology.csv"))

# Figure S10: spring phenology in beech and oak ----

spring <- s10_spring |>
  prepare_legend("culture") |>
  native_panel_factors()

# Assign one panel letter to each species and Robinia combination.
spring_tags <- expand_grid(species = levels(spring$species), robinia = levels(spring$robinia)) |>
  native_panel_factors() |>
  panel_tags()

# Put stand type in the line pattern and precipitation treatment in the colour.
native_spring <- plot_phenology(spring) +
  geom_text(
    data = spring_tags,
    aes(x = Inf, y = Inf, label = tag),
    inherit.aes = FALSE,
    hjust = 1.25,
    vjust = 1.45,
    fontface = "bold",
    size = 2.9
  ) +
  facet_grid(
    species ~ robinia,
    switch = "y",
    labeller = labeller(species = STUDY_SPECIES_LABELS, robinia = STUDY_ROBINIA_LABELS)
  ) +
  series_scales(STUDY_STAND_LINES, stand_type_labels, "Stand") +
  figure_theme() +
  labs(y = NULL)

# Place the species strips outside the shared stage title.
spring_grob <- ggplotGrob(native_spring)
species_strips <- spring_grob$layout$r[startsWith(spring_grob$layout$name, "strip-l")]
spring_panels <- spring_grob$layout[startsWith(spring_grob$layout$name, "panel-"), ]
stopifnot(length(species_strips) == 2L, nrow(spring_panels) == 4L)

stage_title <- grid::textGrob(
  "Spring phenology stage",
  rot = 90,
  gp = grid::gpar(fontsize = 9, fontface = "bold", col = "#222222")
)
title_col <- max(species_strips) + 1L
spring_grob <- gtable::gtable_add_cols(
  spring_grob,
  grid::grobWidth(stage_title) + grid::unit(2, "mm"),
  pos = title_col - 1L
)
spring_grob <- gtable::gtable_add_grob(
  spring_grob,
  stage_title,
  t = min(spring_panels$t),
  b = max(spring_panels$b),
  l = title_col,
  name = "stage-title"
)

save_figure(spring_grob, 10L, 110)
