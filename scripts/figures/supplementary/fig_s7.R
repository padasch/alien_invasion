# Figure S7. Measured shoot and root biomass and root:shoot ratio.
# Inputs: Cleaned harvest masses and planting records.
# Run from the project root in a fresh R session or use run_all.R.

source("scripts/setup.R", local = TRUE)

source("scripts/functions/observations.R", local = TRUE)
source("scripts/functions/harvest_plots.R", local = TRUE)

# Compare the trees with measured shoot and root dry masses ----

# Prepare the three harvest responses for Figure S7 ----

harvest_metrics <- c(
  "Shoot biomass (g)" = "Measured shoot biomass (g)",
  "Root biomass (g)" = "Measured root biomass (g)",
  "Root:shoot biomass (-)" = "Root:shoot ratio"
)
harvest_groups <- c(
  "mono:without robinia", "mixed:without robinia",
  "mono:with robinia", "mixed:with robinia"
)
harvest_group_labels <- c(
  "Monoculture\nWithout\nRobinia",
  "Mixed stand\nWithout\nRobinia",
  "Monoculture\nWith\nRobinia",
  "Mixed stand\nWith\nRobinia"
)

# Attach the assigned treatments to each harvested tree.
pairs <- read_observed("harvest_masses") |>
  inner_join(metadata, by = "tree_id", relationship = "one-to-one")

# Stable order ensures reproducible jitter within precipitation/stand groups.
harvest <- pairs |>
  arrange(species, soiltype, robinia, precipitation, culture, tree_id) |>
  transmute(
    tree_id,
    boxlabel,
    species,
    robinia = gsub("-", " ", robinia),
    precipitation,
    culture,
    `Root biomass (g)` = root_biomass,
    `Shoot biomass (g)` = shoot_biomass,
    `Root:shoot biomass (-)` = root_biomass / shoot_biomass
  ) |>
  pivot_longer(
    all_of(names(harvest_metrics)[c(2, 1, 3)]),
    names_to = "metric",
    values_to = "value"
  ) |>
  mutate(
    species_label = species_factor(species),
    response = factor(metric, names(harvest_metrics), harvest_metrics),
    stand = factor(paste(culture, robinia, sep = ":"), harvest_groups, harvest_group_labels),
    precipitation = factor(precipitation, names(precipitation_colours))
  )

harvest_n <- harvest |>
  count(species, response)
stopifnot(
  nrow(harvest) == 765L,
  nrow(harvest_n) == 6L,
  all(harvest_n$n == if_else(harvest_n$species == "fagus", 128L, 127L)),
  !anyDuplicated(harvest[c("tree_id", "metric")]),
  all(is.finite(harvest$value) & harvest$value > 0),
  all(complete.cases(harvest[c("species_label", "response", "stand", "precipitation")]))
)

ratio_check <- harvest |>
  select(tree_id, response, value) |>
  pivot_wider(names_from = response, values_from = value)

expected_ratio <- ratio_check[["Measured root biomass (g)"]] / ratio_check[["Measured shoot biomass (g)"]]
stopifnot(all(abs(expected_ratio - ratio_check[["Root:shoot ratio"]]) < 1e-12))

# Draw and save the harvest distributions ----

harvest_tags <- expand_grid(
  response = levels(harvest$response),
  species_label = levels(harvest$species_label)
) |>
  mutate(
    response = factor(response, levels(harvest$response)),
    species_label = factor(species_label, levels(harvest$species_label)),
    tag = paste0("(", letters[row_number()], ")")
  )

# Overlay the harvested trees on the treatment distributions.
harvest_plot <- ggplot(harvest, aes(stand, value, fill = precipitation, colour = precipitation)) +
  geom_boxplot(
    alpha = .25,
    width = .62,
    position = position_dodge(width = .72),
    outlier.shape = NA,
    linewidth = .35
  ) +
  geom_point(
    position = position_jitterdodge(
      jitter.width = .22, dodge.width = .72,
      seed = 20261112
    ),
    alpha = .74,
    size = 1,
    show.legend = FALSE
  ) +
  geom_text(
    data = harvest_tags,
    aes(label = tag),
    x = Inf,
    y = Inf,
    inherit.aes = FALSE,
    hjust = 1.18,
    vjust = 1.5,
    fontface = "bold",
    size = 2.8
  ) +
  facet_grid(response ~ species_label, scales = "free_y", switch = "y") +
  scale_fill_manual(values = precipitation_colours, labels = precipitation_labels, name = NULL) +
  scale_colour_manual(values = precipitation_colours, labels = precipitation_labels, name = NULL) +
  scale_y_continuous(expand = expansion(mult = c(.05, .13))) +
  labs(x = NULL, y = NULL) +
  study_theme(9) +
  theme(
    strip.placement = "outside",
    strip.text.y.left = element_text(angle = 90, size = 9, face = "bold"),
    axis.text.x = element_text(size = 7.2, lineheight = .98),
    legend.text = element_text(size = 8),
    panel.spacing.x = grid::unit(5, "mm"),
    panel.spacing.y = grid::unit(2.5, "mm"),
    plot.margin = margin(4, 5, 4, 5)
  )

check_panels(harvest_plot, 6L)
stopifnot(nrow(ggplot_build(harvest_plot)$data[[2L]]) == nrow(harvest))

export_pdf(harvest_plot, 7L, 162)
save_data(harvest, "s7_harvest_observations")
