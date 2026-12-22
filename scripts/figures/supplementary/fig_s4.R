# Figure S4. Estimated and measured shoot biomass.
# Inputs: Run scripts/01_prepare.R first.
# Run from the project root in a fresh R session or use run_all.R.

source("scripts/setup.R", local = TRUE)

source("scripts/functions/observations.R", local = TRUE)
source("scripts/functions/harvest_plots.R", local = TRUE)

# Compare the trees with measured shoot and root dry masses ----

# Attach the assigned treatments to each harvested tree.
pairs <- read_observed("harvest_masses") |>
  inner_join(metadata, by = "tree_id", relationship = "one-to-one")

# Match allometric estimates with measured shoot biomass ----

# Predictions come from each harvested tree's final measured height/diameter.
last_growth <- read_observed("tree_growth") |>
  filter(is.finite(shoot_est_g)) |>
  slice_max(date, n = 1, by = tree_id, with_ties = FALSE)

validation <- pairs |>
  inner_join(
    select(last_growth, tree_id, estimated_shoot_g = shoot_est_g),
    by = "tree_id",
    relationship = "one-to-one"
  ) |>
  arrange(tree_id) |>
  transmute(
    tree_id,
    species,
    robinia,
    precipitation = factor(precipitation, names(precipitation_colours)),
    culture,
    species_label = species_factor(species),
    robinia_label = robinia_factor(robinia),
    estimated_shoot_g,
    harvested_shoot_g = shoot_biomass
  )

stopifnot(
  nrow(validation) == 255L,
  !anyDuplicated(validation$tree_id),
  sum(validation$species == "fagus") == 128L,
  sum(validation$species == "quercus") == 127L
)

# Calculate prediction accuracy in grams ----

# Compare squared prediction errors with variation around the measured mean.
prediction_r2 <- function(observed, predicted) {
  # Compare each estimate with the harvested mass on the 1:1 line.
  total <- sum((observed - mean(observed))^2)
  stopifnot(total > 0)
  1 - sum((observed - predicted)^2) / total
}

# Calculate agreement separately for each species and Robinia group.
prediction_metrics <- function(data, groups) {
  data |>
    summarise(
      n = n(),
      predictive_r_squared = prediction_r2(harvested_shoot_g, estimated_shoot_g),
      # Positive bias means the equation overpredicted measured mass on average.
      mean_bias_g = mean(estimated_shoot_g - harvested_shoot_g),
      rmse_g = sqrt(mean((estimated_shoot_g - harvested_shoot_g)^2)),
      .by = all_of(groups)
    )
}

# Use all matched trees and repeat the calculation within each Robinia group.
overall <- prediction_metrics(validation, c("species", "species_label"))
by_robinia <- prediction_metrics(validation, c("species", "species_label", "robinia_label"))

species_order <- match(names(STUDY_SPECIES_LABELS), overall$species)
reported_r2 <- round(overall$predictive_r_squared[species_order], 2)

stopifnot(all(reported_r2 == c(.77, .92)), nrow(by_robinia) == 4L)

metrics <- bind_rows(
  mutate(overall, scope = "All treatments"),
  mutate(by_robinia, scope = as.character(robinia_label))
) |>
  select(species, species_label, scope, n, predictive_r_squared, mean_bias_g, rmse_g)

# Draw and save the estimated versus harvested comparison ----

limits <- c(1, 210)
stopifnot(
  all(between(validation$estimated_shoot_g, limits[1], limits[2])),
  all(between(validation$harvested_shoot_g, limits[1], limits[2]))
)

validation_labels <- overall |>
  mutate(
    label = sprintf("R²: %.2f", predictive_r_squared),
    label_x = 1.23,
    label_y = 183,
    tag = paste0("(", letters[match(species, names(STUDY_SPECIES_LABELS))], ")")
  )

# Compare the estimates with harvested shoot mass on equal axes.
validation_plot <- ggplot(validation, aes(estimated_shoot_g, harvested_shoot_g)) +
  geom_abline(
    slope = 1,
    intercept = 0,
    linewidth = .4,
    linetype = "dashed",
    colour = "grey40"
  ) +
  geom_point(
    aes(colour = precipitation, shape = robinia_label),
    size = 1.25,
    alpha = .75,
    stroke = .42
  ) +
  geom_text(
    data = validation_labels,
    aes(x = label_x, y = label_y, label = label),
    inherit.aes = FALSE,
    hjust = 0,
    vjust = 1,
    size = 2.8,
    fontface = "bold"
  ) +
  geom_text(
    data = validation_labels,
    aes(label = tag),
    x = Inf,
    y = Inf,
    inherit.aes = FALSE,
    hjust = 2.2,
    vjust = 1.35,
    fontface = "bold",
    size = 2.8
  ) +
  facet_wrap(vars(species_label), nrow = 1L) +
  scale_x_log10("Estimated shoot biomass (g)", breaks = c(1, 10, 100), minor_breaks = NULL) +
  scale_y_log10("Measured shoot biomass (g)", breaks = c(1, 10, 100), minor_breaks = NULL) +
  scale_colour_manual(values = precipitation_colours, labels = precipitation_labels, name = NULL) +
  scale_shape_manual(values = c("Without Robinia" = 16, "With Robinia" = 17), name = NULL) +
  coord_fixed(xlim = limits, ylim = limits, expand = FALSE) +
  study_theme(9) +
  theme(
    axis.title = element_text(size = 9, face = "bold"),
    legend.box = "vertical",
    legend.text = element_text(size = 8),
    legend.spacing.y = grid::unit(.4, "mm"),
    legend.margin = margin(0, 0, 0, 0),
    panel.spacing = grid::unit(5, "mm"),
    plot.margin = margin(4, 5, 3, 5)
  ) +
  guides(
    colour = guide_legend(order = 1, override.aes = list(shape = 16, alpha = 1)),
    shape = guide_legend(order = 2, override.aes = list(colour = "#333333", alpha = 1))
  )

check_panels(validation_plot, 2L)
stopifnot(nrow(ggplot_build(validation_plot)$data[[2L]]) == nrow(validation))

export_pdf(validation_plot, 4L, 108)
write_csv(validation, file.path(build, "data/s4_validation_observations.csv"))
save_data(metrics, "s4_prediction_metrics")
