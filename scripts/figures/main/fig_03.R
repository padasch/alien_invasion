# Figure 3. Shoot growth and quantum yield.
# Inputs: Run scripts/01_prepare.R first.
# Run from the project root in a fresh R session or use run_all.R.

source("scripts/setup.R", local = TRUE)

source("scripts/functions/observations.R", local = TRUE)

# Match the native trees to their treatments and turn relative changes into percentages.
growth <- read_observed("tree_growth") |>
  inner_join(filter(metadata, species %in% names(STUDY_SPECIES_LABELS)), by = "tree_id") |>
  mutate(
    phase = as.character(study_phase(date)),
    biomass_inc_t0_g = shoot_est_g_inc_t0,
    biomass_inc_phase_pct = 100 * shoot_est_g_inc_phase_rel
  )

qy <- read_observed("tree_quantum_yield") |>
  inner_join(metadata, by = "tree_id") |>
  mutate(phase = as.character(study_phase(date)))

# Stack the two growth measures and the quantum yields for a common calculation.
keys <- c("species", "robinia", "precipitation", "culture", "boxlabel", "tree_id", "date", "phase")
long <- bind_rows(
  growth |>
    select(all_of(keys), value = biomass_inc_t0_g) |>
    mutate(metric = "cumulative_biomass"),
  growth |>
    select(all_of(keys), value = biomass_inc_phase_pct) |>
    mutate(metric = "phase_biomass"),
  qy |>
    select(all_of(keys), value = qy) |>
    mutate(metric = "quantum_yield")
) |>
  filter(is.finite(value)) |>
  mutate(date = as.Date(date), tree_id = as.character(tree_id))

# Average trees within containers, then containers within treatments ----

# Each tree contributes one observation to a container mean. Each container
# then contributes equally to its treatment mean and between-container SE.
stopifnot(!anyDuplicated(long[c("tree_id", "date", "metric")]))

# Collapse all tree values for a species, measurement and container into a single row.
container <- long |>
  group_by(across(all_of(c(setdiff(keys, "tree_id"), "metric")))) |>
  summarise(
    value = mean(value),
    n_trees = n(),
    .groups = "drop"
  )

# Group the container means by species, treatment, date and measurement.
summary_keys <- c("species", "robinia", "precipitation", "culture", "date", "phase", "metric")
means <- container |>
  group_by(across(all_of(summary_keys))) |>
  summarise(
    mean = mean(value),
    # A single container gives a mean but no estimate of its sampling error.
    se = if (n() > 1L) sd(value) / sqrt(n()) else NA_real_,
    n_containers = n(),
    n_trees = sum(n_trees),
    .groups = "drop"
  ) |>
  mutate(is_phase_restart = FALSE)

# Restart the relative-growth curves at phase boundaries ----

# Start summer and autumn curves at zero on their preceding phase-end date.
# These drawing aids carry neither sample counts nor uncertainty.

phase_order <- c("Spring", "Summer", "Autumn")
group_keys <- c("species", "robinia", "precipitation", "culture", "metric")

# Locate the last point of the preceding growth phase.
previous_end <- means |>
  filter(metric == "phase_biomass", phase != "Autumn") |>
  summarise(date = max(date), .by = all_of(c(group_keys, "phase"))) |>
  mutate(phase = phase_order[match(phase, phase_order) + 1L])

# Add a plotting point at zero without changing the observed means.
restarts <- previous_end |>
  mutate(
    mean = 0,
    se = NA_real_,
    n_containers = NA_integer_,
    n_trees = NA_integer_,
    is_phase_restart = TRUE
  )

plot_data <- bind_rows(means, restarts) |>
  mutate(
    species = factor(species, levels = names(STUDY_SPECIES_LABELS)),
    robinia = factor(robinia, levels = names(STUDY_ROBINIA_LABELS)),
    metric = factor(metric, levels = c("cumulative_biomass", "phase_biomass", "quantum_yield")),
    line_group = interaction(
      precipitation,
      culture,
      ifelse(metric == "phase_biomass", phase, "all"),
      drop = TRUE
    )
  ) |>
  arrange(metric, species, robinia, precipitation, culture, phase, date)

# Place drought markers below the observed ranges ----

# The two growth rows use grams and percent, respectively.
metric_labels <- c(
  cumulative_biomass = "Est. shoot increment (g)",
  phase_biomass = "Est. shoot incr. rel. (%)",
  quantum_yield = "Quantum yield\n(Fv/Fm)"
)

limits <- means |>
  group_by(metric) |>
  summarise(
    lower = min(c(mean - se, 0), na.rm = TRUE),
    upper = max(c(mean + se, if (unique(metric) == "quantum_yield") 1 else 0), na.rm = TRUE),
    .groups = "drop"
  ) |>
  mutate(
    span = pmax(upper - lower, .01),
    bar_y = lower - .105 * span,
    floor = lower - .145 * span
  )

annotations <- merge(STUDY_DROUGHTS, limits, by = NULL)
annotations$metric <- factor(annotations$metric, levels = levels(plot_data$metric))

# Draw the treatment trajectories ----

make_plot <- function(data) {
  panel_labels <- expand_grid(
    metric = levels(data$metric),
    species = levels(data$species)[levels(data$species) %in% as.character(data$species)],
    robinia = levels(data$robinia)
  ) |>
    mutate(
      label = paste0("(", letters[seq_len(n())], ")"),
      metric = factor(metric, levels = levels(data$metric)),
      species = factor(species, levels = levels(data$species)),
      robinia = factor(robinia, levels = levels(data$robinia))
    )

  # Choose four evenly spaced tick marks within the range of each response.
  four_ticks <- function(lims) {
    span <- diff(lims)
    steps <- sort(as.vector(outer(
      c(1, 1.5, 2, 2.5, 3, 4, 5, 6, 7.5),
      10^seq(floor(log10(span)) - 3, floor(log10(span)) + 1)
    )))
    first <- ceiling(lims[1] / steps) * steps
    available <- floor((lims[2] - first) / steps + 1e-9) + 1L
    eligible <- which(available >= 4L)
    if (!length(eligible)) {
      return(seq(lims[1], lims[2], length.out = 4L))
    }
    i <- max(eligible)
    first[i] + (floor((available[i] - 4L) / 2L) + 0:3) * steps[i]
  }

  p <- ggplot(
    data,
    aes(date, mean,
      colour = precipitation, linetype = culture,
      group = line_group
    )
  ) +
    geom_vline(
      xintercept = STUDY_PHASE_BOUNDS,
      linetype = "dotted",
      colour = "grey50",
      linewidth = .25
    ) +
    geom_hline(yintercept = 0, colour = "grey75", linewidth = .2) +
    geom_ribbon(
      data = filter(data, !is_phase_restart),
      aes(
        ymin = mean - se, ymax = mean + se,
        fill = precipitation
      ),
      colour = NA,
      alpha = .10,
      show.legend = FALSE
    ) +
    geom_line(linewidth = .35) +
    # Only mark dates where an observation was available.
    geom_point(data = filter(data, !is_phase_restart), size = .65, show.legend = FALSE) +
    geom_segment(
      data = annotations,
      aes(x = start, xend = end, y = bar_y, yend = bar_y),
      inherit.aes = FALSE,
      colour = "#E69F00",
      linewidth = .9,
      lineend = "round"
    ) +
    geom_blank(data = limits, aes(y = floor, x = STUDY_X_LIMITS[1]), inherit.aes = FALSE) +
    geom_blank(data = limits, aes(y = upper, x = STUDY_X_LIMITS[1]), inherit.aes = FALSE) +
    geom_text(
      data = panel_labels,
      aes(x = STUDY_X_LIMITS[2], y = Inf, label = label),
      inherit.aes = FALSE,
      colour = "black",
      fontface = "bold",
      size = 10 * 25.4 / 72.27,
      hjust = 1.15,
      vjust = 1.35
    ) +
    scale_colour_manual(
      values = STUDY_PRECIP_COLOURS,
      labels = c(control = "Control precipitation", drought = "Precipitation exclusion"),
      name = "Precipitation"
    ) +
    scale_fill_manual(values = STUDY_PRECIP_COLOURS, guide = "none") +
    scale_linetype_manual(
      values = STUDY_STAND_LINES,
      breaks = names(STUDY_STAND_LINES),
      labels = c(mono = "Monoculture", mixed = "Mixed stand"),
      name = "Stand"
    ) +
    scale_x_date(
      limits = STUDY_X_LIMITS,
      breaks = STUDY_X_BREAKS,
      date_labels = "%b",
      expand = expansion(mult = 0, add = c(4, 4))
    ) +
    # Reserve approximately 10% of the response span above the highest SE band.
    # This keeps the inside panel letters clear without changing observations.
    scale_y_continuous(breaks = four_ticks, expand = expansion(mult = c(0, .09))) +
    labs(x = NULL, y = NULL) +
    study_theme(9) +
    theme(
      axis.text = element_text(size = 8),
      strip.background = element_blank(),
      strip.background.x = element_blank(),
      strip.background.y = element_blank(),
      strip.text = element_text(face = "bold", size = 10),
      strip.text.y.left = element_text(face = "bold", angle = 90, size = 9),
      strip.placement = "outside",
      legend.text = element_text(size = 8),
      legend.title = element_text(size = 8.5),
      legend.box = "horizontal",
      legend.location = "plot",
      legend.margin = margin(0, 0, 0, 0),
      legend.key.spacing.x = grid::unit(1, "mm"),
      legend.spacing.x = grid::unit(2, "mm"),
      legend.key.width = grid::unit(5, "mm"),
      legend.key.height = grid::unit(3, "mm"),
      panel.spacing.x = grid::unit(2, "mm"),
      panel.spacing.y = grid::unit(2, "mm"),
      plot.margin = margin(3, 3, 3, 3)
    )

  p + facet_grid(
    metric ~ species + robinia,
    scales = "free_y",
    switch = "y",
    labeller = labeller(
      metric = metric_labels,
      species = STUDY_SPECIES_LABELS,
      robinia = STUDY_ROBINIA_LABELS
    )
  )
}

# Check the observation counts and save Figure 3 ----

stopifnot(nrow(restarts) == 32, sum(means$n_trees) == nrow(long))

study_save_png(
  make_plot(plot_data),
  file.path(build, "main/fig3_observed_responses.png"),
  width_mm = 158,
  height_mm = 145
)
save_data(plot_data, "fig3_plot_means")
