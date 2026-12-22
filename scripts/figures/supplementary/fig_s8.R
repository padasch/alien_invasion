# Figure S8. Root biomass at comparable shoot biomass.
# Inputs: Run scripts/models/04_root_mass.R.
# Run from the project root in a fresh R session or use run_all.R.

source("scripts/setup.R", local = TRUE)

figure_dir <- file.path(build, "si")
folder <- file.path(build, "data/observed")
step <- "Run scripts/models/04_root_mass.R."
observations <- read_table_file(folder, "harvest_observations", step)
curves <- read_table_file(folder, "fitted_curves", step)

# Draw root mass over the shared range of shoot masses ----

species_labels <- function(data) {
  mutate(
    data,
    species_label = factor(species, names(STUDY_SPECIES_LABELS), STUDY_SPECIES_LABELS),
    robinia = factor(robinia, names(STUDY_ROBINIA_LABELS))
  )
}

tags <- tibble(
  species_label = factor(unname(STUDY_SPECIES_LABELS), unname(STUDY_SPECIES_LABELS)),
  tag = c("(a)", "(b)")
)
colours <- c(`without-robinia` = "#4F6674", `with-robinia` = "#62428C")

# Draw the confidence bands behind the fitted curves and observed masses.
figure <- ggplot(species_labels(curves), aes(shoot_g, root_g, colour = robinia)) +
  geom_ribbon(
    aes(ymin = lower_g, ymax = upper_g, fill = robinia),
    colour = NA,
    alpha = .15,
    show.legend = FALSE
  ) +
  geom_point(
    data = species_labels(filter(observations, in_plot)),
    aes(shoot_biomass, root_biomass),
    alpha = .57,
    size = 1.1,
    show.legend = FALSE
  ) +
  geom_line(linewidth = .65) +
  geom_text(
    data = tags,
    aes(label = tag),
    x = Inf,
    y = Inf,
    inherit.aes = FALSE,
    hjust = 1.18,
    vjust = 1.42,
    fontface = "bold",
    size = 3.15
  ) +
  facet_wrap(vars(species_label), nrow = 1, scales = "free_x") +
  scale_colour_manual(values = colours, labels = STUDY_ROBINIA_LABELS) +
  scale_fill_manual(values = colours) +
  scale_x_continuous(breaks = scales::breaks_pretty(n = 4)) +
  scale_y_continuous(limits = c(0, NA), expand = expansion(mult = c(.01, .13))) +
  labs(
    x = "Measured shoot biomass (g)",
    y = "Measured root biomass (g)",
    colour = NULL
  ) +
  study_theme(9) +
  theme(
    axis.title = element_text(face = "bold"),
    legend.key.width = grid::unit(8, "mm"),
    legend.margin = margin(0, 0, 0, 0),
    plot.margin = margin(4, 5, 4, 5)
  )

# Check and save Figure S8 and its underlying values ----

built <- ggplot_build(figure)
stopifnot(
  nrow(built$layout$layout) == 2L,
  nrow(built$data[[2L]]) == sum(observations$in_plot),
  nrow(built$data[[3L]]) == nrow(curves)
)

ggsave(
  file.path(figure_dir, "fig_s8.pdf"),
  figure,
  device = grDevices::cairo_pdf,
  width = 169,
  height = 88,
  units = "mm",
  bg = "white"
)
