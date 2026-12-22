# Figure S6. Height, diameter and shoot growth.
# Inputs: Run scripts/models/03_plants.R first.
# Run from the project root in a fresh R session or use run_all.R.

source("scripts/setup.R", local = TRUE)

source("scripts/functions/heatmap.R", local = TRUE)

# Fig. S6: compare the measured sizes and increments with estimated shoot growth.

# Set the order of the growth measurements ----

measured <- c(
  height = "Height",
  height_inc_t0 = "Absolute height incr.",
  height_inc_phase_pct = "Phase-wise height incr.",
  diameter = "Basal diameter",
  diameter_inc_t0 = "Absolute diameter incr.",
  diameter_inc_phase_pct = "Phase-wise diameter incr."
)
rows <- c(measured, STUDY_SHOOT_EFFECT_LABELS)

# Read the same identifiers, estimates and intervals from both effect tables.
fields <- c(
  "species", "response", "term", "display_estimate", "kr_excludes_zero",
  "kr_lower_sd", "kr_upper_sd"
)

# Combine height and diameter estimates with the Figure 4 shoot estimates ----

estimates <- read_table_file(tables, "size_overall", "Run scripts/models/03_plants.R.") |>
  filter(response %in% names(measured), term %in% names(heatmap_columns)) |>
  select(all_of(fields))

fig4 <- plant_overall |>
  filter(response %in% names(STUDY_SHOOT_EFFECT_LABELS)) |>
  select(all_of(fields))
cells <- bind_rows(estimates, fig4) |>
  mutate(
    species = factor(species, names(STUDY_SPECIES_LABELS), STUDY_SPECIES_LABELS),
    response = factor(response, rev(names(rows)), rev(unname(rows))),
    heading = factor(
      if_else(term %in% names(heatmap_columns)[1:3], "Direct effect", "Interaction effect"),
      levels = c("Direct effect", "Interaction effect")
    ),
    term = factor(term, names(heatmap_columns), unname(heatmap_columns)),
    # Use unrounded interval bounds to decide which numbers to print.
    label = if_else(kr_excludes_zero, sprintf("%.2f", display_estimate), "")
  )

stopifnot(
  nrow(cells) == length(rows) * length(heatmap_columns) * 2L,
  !anyNA(cells),
  !anyDuplicated(cells[c("species", "response", "term")]),
  all(is.finite(cells$display_estimate)),
  max(abs(cells$display_estimate)) <= 2,
  identical(cells$kr_excludes_zero, cells$kr_lower_sd > 0 | cells$kr_upper_sd < 0)
)

# Plot growth responses on a common effect scale ----

plot <- ggplot(cells, aes(term, response, fill = display_estimate)) +
  geom_tile(colour = "white", linewidth = .45) +
  geom_hline(yintercept = c(2.5, 5.5), colour = "#A6A6A6", linewidth = .23) +
  geom_text(aes(label = label), colour = "#222222", size = 7.7 / ggplot2::.pt) +
  facet_grid(
    rows = vars(species),
    cols = vars(heading),
    scales = "free_x",
    space = "free_x",
    switch = "y"
  ) +
  scale_x_discrete(expand = expansion(add = .5)) +
  scale_y_discrete(expand = expansion(add = .5)) +
  scale_fill_gradient2(
    name = "Standardised effect",
    low = "#D65F5F",
    mid = "white",
    high = "#3C6E8F",
    limits = c(-2, 2),
    breaks = c(-2, 0, 2),
    guide = guide_colourbar(
      direction = "horizontal",
      title.position = "top",
      title.hjust = .5,
      barwidth = grid::unit(48, "mm"),
      barheight = grid::unit(3, "mm")
    )
  ) +
  labs(x = NULL, y = NULL) +
  study_theme(9) +
  theme(
    panel.border = element_blank(),
    panel.grid = element_blank(),
    axis.line = element_blank(),
    axis.ticks = element_blank(),
    strip.background = element_blank(),
    strip.placement = "outside",
    strip.text = element_text(size = 10, face = "bold"),
    strip.text.y.left = element_text(angle = 90),
    strip.switch.pad.grid = grid::unit(1.8, "mm"),
    axis.text.y = element_text(size = 8.2),
    axis.text.x = element_text(size = 7.4, lineheight = .92),
    panel.spacing.x = grid::unit(3.5, "mm"),
    panel.spacing.y = grid::unit(3.5, "mm"),
    legend.position = "bottom",
    legend.text = element_text(size = 8),
    legend.title = element_text(size = 8.5),
    plot.margin = margin(2, 3, 2, 3)
  )

# Save the supplementary heatmap ----

ggsave(
  file.path(build, "si", "fig_s6.pdf"),
  plot,
  device = pdf_device,
  width = 158,
  height = 127,
  units = "mm",
  bg = "white"
)
