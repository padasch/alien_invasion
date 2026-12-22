# Read the dated estimates fitted once in the plant model step.
plant_temporal <- read_table_file(tables, "plant_temporal", "Run scripts/models/03_plants.R.")

# Figures 5, S12, S13 and S14 share the same date, species and treatment layout.

# Draw date-specific effects on a shared time axis ----

draw_temporal <- function(effects, response_labels, term_labels, colours, expected_n,
                          drought_y = NULL, y_breaks = NULL) {
  stopifnot(
    nrow(effects) == expected_n,
    all(effects$response %in% names(response_labels)),
    all(effects$species %in% names(STUDY_SPECIES_LABELS)),
    setequal(effects$term, names(term_labels)),
    all(count(effects, species, response, date)$n == length(term_labels)),
    !anyDuplicated(effects[c("species", "response", "date", "term")]),
    all(is.finite(effects$kr_df) & effects$kr_df > 0),
    all(is.finite(effects$kr_lower_sd) & is.finite(effects$kr_upper_sd) &
      effects$kr_lower_sd < effects$standardised_estimate &
      effects$standardised_estimate < effects$kr_upper_sd)
  )

  # Start a new line at each phase boundary for phase-wise growth.
  effects <- effects |>
    mutate(
      response_label = factor(response,
        levels = names(response_labels),
        labels = response_labels
      ),
      species_label = factor(species,
        levels = names(STUDY_SPECIES_LABELS),
        labels = STUDY_SPECIES_LABELS
      ),
      segment = if_else(response == "biomass_inc_phase_pct", phase, "continuous")
    )
  panel_labels <- expand_grid(
    response_label = factor(levels(effects$response_label), levels = levels(effects$response_label)),
    species_label = factor(levels(effects$species_label), levels = levels(effects$species_label))
  ) |>
    mutate(
      label = paste0("(", letters[seq_len(n())], ")"),
      label_date = as.Date(Inf, origin = "1970-01-01")
    )

  # Mark droughts in measured panels only. The oak canopy panel is empty.
  observed_panels <- distinct(effects, response_label, species_label)
  available_droughts <- cross_join(observed_panels, STUDY_DROUGHTS)
  missing <- anti_join(panel_labels, observed_panels, by = c("response_label", "species_label"))
  if (nrow(missing)) {
    stopifnot(
      nrow(missing) == 1L,
      missing$species_label == "Oak",
      missing$response_label == "Senescence (%)"
    )
  }

  # Include every confidence interval when setting the common vertical limits.
  extent <- range(c(-2, -1, 0, 1, effects$kr_lower_sd, effects$kr_upper_sd))
  span <- diff(extent)
  if (is.null(y_breaks)) {
    y_breaks <- pretty(extent, n = 5)
    y_breaks <- y_breaks[y_breaks >= extent[1] & y_breaks <= extent[2]]
  }
  # Fig. 5 places drought bars on the −2 SD grid line. The supplementary
  # figures leave a separate band for them below their confidence intervals.
  if (is.null(drought_y)) {
    drought_y <- extent[1] - .11 * span
    y_limits <- extent + c(-.18, .06) * span
  } else {
    y_limits <- range(extent, drought_y) + c(-.02, .06) * span
  }

  time_limits <- range(effects$date)
  breaks <- c(time_limits[1], as.Date(c("2025-07-01", "2025-09-01", "2025-11-01", "2025-12-01")))
  breaks <- breaks[breaks >= time_limits[1] & breaks <= time_limits[2]]
  missing$date <- rep(time_limits[1] + floor(as.numeric(diff(time_limits)) / 2), nrow(missing))

  show_three_way <- "robinia_precipitation_culture" %in% names(term_labels)
  line_mapping <- if (show_three_way) aes(linetype = term) else aes()
  point_mapping <- if (show_three_way) aes(shape = term) else aes()

  chart <- ggplot(
    effects,
    aes(date, standardised_estimate,
      colour = term,
      group = interaction(term, segment)
    )
  ) +
    geom_vline(
      xintercept = STUDY_PHASE_BOUNDS,
      colour = "grey50",
      linetype = "dotted",
      linewidth = .4
    ) +
    # Zero means the model found the same fitted response on both sides of the comparison.
    geom_hline(yintercept = 0, colour = "grey45", linewidth = .35, linetype = "42") +
    # The coloured band spans the lower and upper confidence limits at each date.
    geom_ribbon(
      aes(ymin = kr_lower_sd, ymax = kr_upper_sd, fill = term),
      alpha = .14,
      colour = NA
    ) +
    # Connect consecutive measurements of the same effect within each segment.
    geom_line(line_mapping, linewidth = .55) +
    # Mark the fitted effect on each actual measurement date.
    geom_point(point_mapping, size = 1.2) +
    geom_segment(
      # Draw the drought periods only in panels with observations.
      data = available_droughts,
      aes(x = start, xend = end),
      y = drought_y, yend = drought_y,
      inherit.aes = FALSE,
      colour = "#E69F00",
      linewidth = 1.4,
      lineend = "round"
    ) +
    geom_text(
      data = panel_labels,
      aes(x = label_date, y = Inf, label = label),
      inherit.aes = FALSE,
      hjust = 1.2,
      vjust = 1.4,
      fontface = "bold",
      size = 3.5
    ) +
    geom_text(
      # Explain the blank oak panel because autumn foliage was scored in beech only.
      data = missing,
      aes(x = date, y = 0, label = "Unavailable for oak"),
      inherit.aes = FALSE,
      colour = "grey30",
      size = 2.8,
      nudge_y = .08 * span
    ) +
    # Give each trait a row and each species a column.
    facet_grid(response_label ~ species_label, switch = "y") +
    scale_colour_manual(
      values = colours,
      breaks = names(term_labels),
      labels = unname(term_labels),
      name = NULL
    ) +
    scale_fill_manual(
      values = colours,
      breaks = names(term_labels),
      labels = unname(term_labels),
      name = NULL
    ) +
    scale_x_date(
      limits = time_limits,
      breaks = breaks,
      date_labels = "%b",
      expand = expansion(mult = .025)
    ) +
    scale_y_continuous(limits = y_limits, breaks = y_breaks) +
    labs(x = NULL, y = NULL) +
    study_theme(9) +
    theme(
      legend.position = "bottom",
      axis.text = element_text(size = 8),
      strip.placement = "outside",
      legend.key.width = grid::unit(5, "mm"),
      legend.text = element_text(size = 8),
      legend.margin = margin(2, 0, 0, 0),
      panel.spacing = grid::unit(4, "mm"),
      plot.margin = margin(4, 4, 4, 4)
    )
  if (show_three_way) {
    # Use a diamond and dashed line to identify the three-way interaction in print.
    legend <- guide_legend(nrow = 2, theme = theme(legend.byrow = TRUE))
    chart <- chart +
      scale_linetype_manual(
        values = setNames(c(rep("solid", 3), "42"), names(term_labels)),
        breaks = names(term_labels),
        labels = unname(term_labels),
        name = NULL
      ) +
      scale_shape_manual(
        values = setNames(c(rep(16, 3), 18), names(term_labels)),
        breaks = names(term_labels),
        labels = unname(term_labels),
        name = NULL
      ) +
      guides(colour = legend, fill = legend, linetype = legend, shape = legend)
  }

  # Compare the plotted ribbon boundaries with their model confidence limits.
  built <- ggplot_build(chart)
  ribbon <- built$data[[3L]]
  points <- built$data[[5L]]
  # Sort the saved values and the drawing coordinates in the same order.
  expected_intervals <- order(as.numeric(effects$date), effects$kr_lower_sd, effects$kr_upper_sd)
  plot_intervals <- order(ribbon$x, ribbon$ymin, ribbon$ymax)
  panels <- built$layout$layout
  stopifnot(
    nrow(panels) == 6L,
    identical(as.character(panels$response_label), rep(unname(response_labels), each = 2L)),
    identical(as.character(panels$species_label), rep(unname(STUDY_SPECIES_LABELS), 3L)),
    nrow(ribbon) == expected_n,
    nrow(points) == expected_n,
    identical(ribbon$x[plot_intervals], as.numeric(effects$date)[expected_intervals]),
    identical(ribbon$ymin[plot_intervals], effects$kr_lower_sd[expected_intervals]),
    identical(ribbon$ymax[plot_intervals], effects$kr_upper_sd[expected_intervals]),
    identical(sort(points$y), sort(effects$standardised_estimate))
  )

  # Put the common units label between the trait names and the axes.
  grob <- ggplotGrob(chart)
  strips <- grob$layout$r[grepl("^strip-l", grob$layout$name)]
  panel_rows <- grob$layout[grepl("^panel-", grob$layout$name), ]
  units_title <- grid::textGrob("Standardised treatment difference",
    rot = 90,
    gp = grid::gpar(fontsize = 9, fontface = "bold", col = "#222222")
  )
  units_col <- max(strips) + 1L
  grob <- gtable::gtable_add_cols(
    grob,
    grid::grobWidth(units_title) + grid::unit(2, "mm"),
    pos = units_col - 1L
  )
  grob <- gtable::gtable_add_grob(
    grob,
    units_title,
    t = min(panel_rows$t),
    b = max(panel_rows$b),
    l = units_col,
    name = "standardised-units-title"
  )
  stopifnot(
    max(strips) < units_col,
    units_col < min(grob$layout$l[grepl("^axis-l", grob$layout$name)])
  )
  grob
}

# Select the traits and treatment terms for each figure ----

response_labels <- c(
  STUDY_SHOOT_EFFECT_LABELS,
  qy = "Quantum yield"
)
physiology_labels <- c(
  chl = "Chlorophyll",
  condition = "Vitality",
  remaining_green = "Senescence (%)"
)
direct_labels <- c(
  robinia = "Robinia addition",
  precipitation = "Precipitation exclusion",
  culture = "Mixed stand"
)
interaction_labels <- c(
  robinia_precipitation = "Robinia × precipitation",
  robinia_culture = "Robinia × stand",
  precipitation_culture = "Precipitation × stand",
  robinia_precipitation_culture = "Robinia × precipitation × stand"
)
interaction_colours <- c(
  robinia_precipitation = "#0072B2",
  robinia_culture = "#CC79A7",
  precipitation_culture = "#78652D",
  robinia_precipitation_culture = "#303030"
)

effects <- filter(plant_temporal, response %in% names(response_labels))

# The other responses form the direct and interaction panels in S12 and S14.
physiology <- filter(plant_temporal, response %in% names(physiology_labels))
stopifnot(
  max(effects$date[effects$response == "qy" & effects$species == "fagus"]) == as.Date("2025-10-20"),
  max(effects$date[effects$response == "qy" & effects$species == "quercus"]) == as.Date("2025-11-12")
)

# Draw the direct effects and interactions ----

direct <- filter(effects, kind == "average")
interactions <- filter(effects, kind != "average")
