source("scripts/functions/observations.R", local = TRUE)

# Collect the observed growth, physiology and spring measurements ----

growth <- read_observed("tree_growth") |>
  select(tree_id, date, height, diameter, height_inc_t0, diameter_inc_t0) |>
  arrange(tree_id, date)
stopifnot(!anyDuplicated(growth[c("tree_id", "date")]))

# Check the cleaned absolute increments against each tree's first measurement.
growth_baselines <- growth |>
  group_by(tree_id) |>
  mutate(
    height_expected = height - first(height),
    diameter_expected = diameter - first(diameter)
  ) |>
  ungroup()

stopifnot(
  isTRUE(all.equal(growth_baselines$height_inc_t0, growth_baselines$height_expected)),
  isTRUE(all.equal(growth_baselines$diameter_inc_t0, growth_baselines$diameter_expected))
)

growth <- growth |>
  pivot_longer(cols = -c(tree_id, date), names_to = "metric", values_to = "value")

# Use one value column so all three traits can be averaged in the same way.
physiology <- bind_rows(
  read_observed("tree_chlorophyll") |>
    transmute(
      tree_id,
      date,
      metric = "chlorophyll",
      value = chl
    ),
  read_observed("tree_condition") |>
    transmute(
      tree_id,
      date,
      metric = "vitality",
      # Express the reversed vitality scores as percentages for the time series.
      value = 100 * (condition - 1) / 3
    ),
  read_observed("tree_senescence") |>
    transmute(
      tree_id,
      date,
      metric = "senescence",
      value = remaining_green
    )
)

# The observed spring figure shows all four stages in order.
phenology <- read_observed("tree_phenology_transitions") |>
  filter(stage %in% 1:4) |>
  transmute(
    tree_id,
    stage,
    value = doy
  )

# Attach treatments using the planting records ----

tree_design <- select(metadata, tree_id, species, boxlabel, native_stand, culture, precipitation, robinia)

observations <- bind_rows(growth, physiology) |>
  filter(is.finite(value)) |>
  left_join(tree_design, by = "tree_id", relationship = "many-to-one")
phenology <- phenology |>
  filter(is.finite(value)) |>
  left_join(tree_design, by = "tree_id", relationship = "many-to-one")

stopifnot(
  !anyNA(observations),
  !anyNA(phenology),
  !anyDuplicated(observations[c("tree_id", "date", "metric")]),
  !anyDuplicated(phenology[c("tree_id", "stage")])
)

# Calculate treatment means and standard errors across containers ----

equal_container_means <- function(data, groups) {
  # First give each tree one contribution to its container mean.
  boxes <- data |>
    group_by(across(all_of(c(groups, "boxlabel")))) |>
    summarise(
      value = mean(value),
      n_trees = n_distinct(tree_id),
      .groups = "drop"
    )

  # Then give each container one contribution to the treatment mean and SE.
  means <- boxes |>
    group_by(across(all_of(groups))) |>
    summarise(
      mean = mean(value),
      se = sd(value) / sqrt(n()),
      n_containers = n(),
      n_trees = sum(n_trees),
      .groups = "drop"
    )

  stopifnot(
    sum(means$n_trees) == nrow(data),
    all(means$n_containers > 0L),
    all(is.finite(means$mean)),
    all(is.finite(means$se) == (means$n_containers > 1L))
  )
  means
}

# Separate Robinia from beech and oak ----

growth_order <- c("height", "height_inc_t0", "diameter", "diameter_inc_t0")
physiology_order <- c("chlorophyll", "vitality", "senescence")
metric_names <- c(
  height = "Height (cm)",
  height_inc_t0 = "Height increment (cm)",
  diameter = "Diameter (mm)",
  diameter_inc_t0 = "Diameter increment (mm)",
  chlorophyll = "Chlorophyll (SPAD)",
  vitality = "Vitality (%)",
  senescence = "Senescence (%)"
)

native <- filter(observations, species %in% names(STUDY_SPECIES_LABELS))
native_phenology <- filter(phenology, species %in% names(STUDY_SPECIES_LABELS))
robinia <- filter(observations, species == "robinia", metric %in% c(growth_order, "vitality"))
robinia_phenology <- filter(phenology, species == "robinia")

stopifnot(
  nrow(robinia) > 0L,
  nrow(robinia_phenology) > 0L,
  all(robinia$robinia == "with-robinia"),
  all(robinia_phenology$robinia == "with-robinia"),
  !any(native$species == "quercus" & native$metric == "senescence")
)

# Height and diameter measurements ended on different dates for Robinia.
cutoffs <- robinia |>
  filter(metric %in% growth_order) |>
  group_by(metric) |>
  summarise(last_date = max(date), .groups = "drop") |>
  arrange(match(metric, growth_order))

stopifnot(
  identical(cutoffs$metric, growth_order),
  identical(
    as.character(cutoffs$last_date),
    rep(c("2025-08-05", "2025-09-29"), each = 2L)
  )
)

# Save the observations underlying each figure ----

native_keys <- c("species", "robinia", "precipitation", "culture")
s3_time <- equal_container_means(robinia, c("metric", "date", "precipitation", "native_stand"))
s3_spring <- equal_container_means(robinia_phenology, c("stage", "precipitation", "native_stand"))
s5_time <- equal_container_means(filter(native, metric %in% growth_order), c(native_keys, "metric", "date"))
s9_time <- equal_container_means(
  filter(native, metric %in% physiology_order),
  c(native_keys, "metric", "date")
)
s10_spring <- equal_container_means(native_phenology, c(native_keys, "stage"))

stopifnot(
  nrow(s3_time) == 210L,
  nrow(s3_spring) == 24L,
  nrow(s5_time) == 576L,
  nrow(s9_time) == 472L,
  nrow(s10_spring) == 64L
)

# Set up the shared colours, line types and panel layout ----

stand_lines <- c(fagus = "solid", quercus = "dotdash", mixed = STUDY_STAND_LINES[["mixed"]])
stand_labels <- c(fagus = "Beech monoculture", quercus = "Oak monoculture", mixed = "Mixed stand")
stand_type_labels <- c(mono = "Monoculture", mixed = "Mixed stand")

figure_theme <- function() study_theme(9) +
  theme(
    axis.text = element_text(size = 8),
    axis.title = element_text(size = 9, face = "bold"),
    legend.box = "horizontal",
    legend.text = element_text(size = 8),
    legend.title = element_text(size = 8.5),
    legend.key.width = grid::unit(5, "mm"),
    legend.margin = margin(1, 1, 1, 1),
    legend.box.spacing = grid::unit(1, "mm"),
    panel.spacing.x = grid::unit(3, "mm"),
    panel.spacing.y = grid::unit(3, "mm"),
    strip.placement = "outside",
    strip.text = element_text(size = 8.5, face = "bold"),
    plot.margin = margin(3, 3, 3, 3)
  )

series_scales <- function(lines, labels, title) {
  list(
    scale_colour_manual(
      values = STUDY_PRECIP_COLOURS,
      breaks = names(STUDY_PRECIP_COLOURS),
      labels = c("Normal precipitation", "Precipitation exclusion"),
      name = NULL
    ),
    scale_fill_manual(values = STUDY_PRECIP_COLOURS, guide = "none"),
    scale_linetype_manual(values = lines, breaks = names(lines), labels = labels, name = title),
    guides(
      colour = guide_legend(order = 1, override.aes = list(linetype = "solid")),
      linetype = guide_legend(order = 2, override.aes = list(colour = "#333333"))
    )
  )
}

# Robinia has three possible native neighbours. Beech and oak each have two stand types.
prepare_legend <- function(data, line_variable) {
  data |>
    mutate(
      precipitation = factor(precipitation, levels = names(STUDY_PRECIP_COLOURS)),
      line_type = factor(
        .data[[line_variable]],
        levels =
          if (line_variable == "native_stand") names(stand_lines) else names(STUDY_STAND_LINES)
      )
    )
}

# Show the mean on the vertical axis and measurement date on the horizontal axis.
plot_trajectory <- function(data) {
  ggplot(
    data,
    aes(
      date,
      mean,
      colour = precipitation,
      linetype = line_type,
      group = interaction(precipitation, line_type)
    )
  ) +
    # Draw one standard error above and below each treatment mean.
    geom_ribbon(
      data = filter(data, is.finite(se)),
      aes(ymin = mean - se, ymax = mean + se, fill = precipitation),
      colour = NA,
      linetype = "solid",
      alpha = .15,
      show.legend = FALSE
    ) +
    geom_line(linewidth = .45) +
    geom_point(size = .7, show.legend = FALSE)
}

# For spring stages, the mean measurement is a date on the horizontal axis.
plot_phenology <- function(data) {
  ggplot(
    data,
    aes(
      mean,
      stage,
      colour = precipitation,
      linetype = line_type,
      group = interaction(precipitation, line_type)
    )
  ) +
    geom_segment(
      data = filter(data, is.finite(se)),
      # Show uncertainty in the mean day of year for reaching this stage.
      aes(x = mean - se, xend = mean + se, yend = stage),
      linewidth = .35,
      linetype = "solid",
      show.legend = FALSE
    ) +
    geom_line(linewidth = .45) +
    geom_point(size = .7, show.legend = FALSE) +
    scale_y_continuous(breaks = 1:4, expand = expansion(add = c(.15, .4))) +
    labs(x = "Mean day of year", y = "Spring phenology stage")
}

save_figure <- function(figure, number, height_mm) {
  ggsave(
    file.path(figure_dir, paste0("fig_s", number, ".pdf")),
    figure,
    device = cairo_pdf,
    width = 169,
    height = height_mm,
    units = "mm",
    bg = "white"
  )
}

# Use one set of calendar ticks for panels with the same limits.
date_axis <- function(limits, breaks = STUDY_X_BREAKS) {
  scale_x_date(
    limits = limits,
    breaks = breaks,
    date_labels = "%b",
    expand = expansion(add = c(4, 4))
  )
}

last_plot_date <- as.Date(Inf, origin = "1970-01-01")
range_for_bar <- function(data) {
  limits <- range(
    data$mean + ifelse(is.na(data$se), 0, data$se),
    data$mean - ifelse(is.na(data$se), 0, data$se)
  )
  c(limits[1] - max(diff(limits), .01) * .10, limits[2])
}

native_panel_factors <- function(data) {
  data |>
    mutate(
      species = factor(species, levels = names(STUDY_SPECIES_LABELS)),
      robinia = factor(robinia, levels = names(STUDY_ROBINIA_LABELS))
    )
}

# Give each panel a letter in reading order.
panel_tags <- function(data) {
  data |>
    mutate(tag = paste0("(", letters[seq_len(n())], ")"))
}

# Figures S5 and S9: native growth and physiology ----

# Arrange the observed data with separate panels for the two Robinia treatments.
native_trajectory <- function(data, metrics, limits, breaks = STUDY_X_BREAKS) {
  data <- data |>
    prepare_legend("culture") |>
    native_panel_factors() |>
    mutate(metric = factor(metric, levels = metrics))
  panel_layout <- expand_grid(
    metric = factor(metrics, levels = metrics),
    species = levels(data$species),
    robinia = levels(data$robinia)
  ) |>
    native_panel_factors() |>
    panel_tags()

  available <- distinct(data, metric, species, robinia)
  unavailable <- anti_join(panel_layout, available, by = c("metric", "species", "robinia"))

  anchors <- data |>
    group_by(metric) |>
    summarise(
      bar_y = range_for_bar(pick(mean, se))[1], .groups = "drop"
    )
  drought <- available |>
    left_join(anchors, by = "metric") |>
    cross_join(STUDY_DROUGHTS)
  phases <- available |>
    cross_join(tibble(boundary = STUDY_PHASE_BOUNDS))

  p <- plot_trajectory(data) +
    geom_vline(
      data = phases,
      aes(xintercept = boundary),
      linetype = "dotted",
      colour = "grey50",
      linewidth = .25
    ) +
    geom_segment(
      data = drought,
      aes(x = start, xend = end, y = bar_y, yend = bar_y),
      inherit.aes = FALSE,
      colour = "#E69F00",
      linewidth = .9,
      lineend = "round"
    ) +
    geom_text(
      data = panel_layout,
      aes(x = last_plot_date, y = Inf, label = tag),
      inherit.aes = FALSE,
      hjust = 1.25,
      vjust = 1.45,
      fontface = "bold",
      size = 2.8
    ) +
    facet_grid(
      metric ~ species + robinia,
      scales = "free_y",
      switch = "y",
      labeller = labeller(
        metric = metric_names,
        species = STUDY_SPECIES_LABELS,
        robinia = STUDY_ROBINIA_LABELS
      )
    ) +
    series_scales(STUDY_STAND_LINES, stand_type_labels, "Stand") +
    date_axis(limits, breaks) +
    scale_y_continuous(n.breaks = 4, expand = expansion(mult = c(.02, .13))) +
    labs(x = NULL, y = NULL) +
    figure_theme()

  # Oak had no autumn green-canopy series. Label the empty panels explicitly.
  if (nrow(unavailable)) {
    unavailable$label_x <- limits[1] + as.numeric(diff(limits)) / 2
    unavailable$label_y <- 50
    p <- p +
      geom_text(
        data = unavailable,
        aes(label_x, label_y, label = "Unavailable"),
        inherit.aes = FALSE,
        size = 2.7,
        colour = "#666666"
      )
  }

  stopifnot(nrow(ggplot_build(p)$layout$layout) == nrow(panel_layout))
  p
}

# Anchor the vitality scale at the same endpoints in Figs. S3 and S9.
vitality_axis <- scale_y_continuous(
  breaks = c(0, 50, 100),
  limits = function(limits) range(limits, 0, 100),
  expand = expansion(mult = c(.02, .13))
)
