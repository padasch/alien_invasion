# Figure S2. Daily soil water potential.
# Inputs: Cleaned daily medians for the 24 sensors in block 2.
# Run from the project root in a fresh R session or use run_all.R.

source("scripts/setup.R", local = TRUE)

data_dir <- file.path(build, "data/water")

# Match each sensor to its treatment group before averaging by day.
swp_start <- as.Date("2025-03-01")
swp_end <- as.Date("2025-11-30")
sensor_days <- read_clean("swp_daily") |>
  left_join(read_clean("meta_box"), by = "boxlabel", relationship = "many-to-one")

# Average the reporting containers in each treatment for Fig. S2 ----

# Include every calendar day so the plot shows a gap when no sensor reported.
swp_trajectory <- sensor_days |>
  summarise(
    swp_kpa = mean(swp_kpa),
    n_containers = n(),
    .by = c(date, robinia, precipitation, culture)
  ) |>
  # Insert rows for unobserved days before splitting the lines.
  complete(
    date = seq.Date(swp_start, swp_end, by = "day"),
    robinia, precipitation, culture,
    fill = list(n_containers = 0L)
  ) |>
  arrange(robinia, precipitation, culture, date) |>
  mutate(
    # Start a new line after each day without a valid sensor measurement.
    segment = cumsum(n_containers == 0L),
    .by = c(robinia, precipitation, culture)
  )

write_csv(swp_trajectory, file.path(data_dir, "swp_treatment_days.csv"))

# Figure S2. Lower-substrate soil water potential by treatment.

# Prepare one trajectory per precipitation and stand treatment ----

precipitation_labels <- c(control = "Normal precipitation", drought = "Precipitation exclusion")
stand_type_labels <- c(mono = "Monoculture", mixed = "Mixed stand")
precipitation_colours <- STUDY_PRECIP_COLOURS
robinia_factor <- function(x) factor(x, names(STUDY_ROBINIA_LABELS), STUDY_ROBINIA_LABELS)

swp_trajectory <- swp_trajectory |>
  mutate(
    robinia_label = robinia_factor(robinia),
    precipitation = factor(precipitation, names(precipitation_colours)),
    culture = factor(culture, names(stand_type_labels))
  )

# Interrupt the line when a day has no qualifying sensor. A single
# observation between two gaps is drawn as a point.
swp_segments <- swp_trajectory |>
  filter(n_containers > 0L) |>
  group_by(robinia, precipitation, culture, segment) |>
  mutate(segment_days = n()) |>
  ungroup()

# Set the signed-log axis and instrument accuracy limit ----

teros21_dry_limit <- -100
# Keep the labels in kPa when spacing the ticks on the transformed axis.
swp_ticks <- c(-100000, -1000, teros21_dry_limit, 0)
swp_tick_labels <- as.expression(list(quote(-10^5), quote(-10^3), quote(-10^2), 0))
swp_tags <- tibble(
  robinia_label = robinia_factor(names(STUDY_ROBINIA_LABELS)),
  tag = c("(a)", "(b)")
)

# Draw the observed trajectories, drought windows and dry-range shading ----

swp_plot <- ggplot(
  swp_segments,
  aes(
    date, swp_kpa,
    colour = precipitation, linetype = culture,
    group = interaction(precipitation, culture, segment)
  )
) +
  annotate(
    "rect",
    xmin = as.Date(-Inf, origin = "1970-01-01"),
    xmax = as.Date(Inf, origin = "1970-01-01"), ymin = -Inf,
    ymax = teros21_dry_limit,
    fill = "grey92", alpha = .8
  ) +
  geom_vline(
    xintercept = STUDY_PHASE_BOUNDS, colour = "grey65", linetype = "dotted",
    linewidth = .34
  ) +
  geom_line(data = filter(swp_segments, segment_days > 1L), linewidth = .47) +
  geom_point(data = filter(swp_segments, segment_days == 1L), size = .55, show.legend = FALSE) +
  geom_segment(
    data = STUDY_DROUGHTS,
    aes(x = start, xend = end, y = -125000, yend = -125000),
    inherit.aes = FALSE, colour = "#E69F00", linewidth = 1.15,
    lineend = "round"
  ) +
  geom_text(
    data = STUDY_DROUGHTS, aes(x = mid, y = -70000, label = label),
    inherit.aes = FALSE, colour = "#946100", size = 2.7
  ) +
  geom_text(
    data = swp_tags, aes(label = tag), x = Inf, y = Inf, inherit.aes = FALSE,
    hjust = 1.16, vjust = 1.35, fontface = "bold", size = 2.8
  ) +
  facet_wrap(vars(robinia_label), nrow = 1L) +
  scale_colour_manual(values = precipitation_colours, labels = precipitation_labels, name = NULL) +
  scale_linetype_manual(values = STUDY_STAND_LINES, labels = stand_type_labels, name = NULL) +
  scale_x_date(
    breaks = as.Date(c("2025-03-01", "2025-06-01", "2025-09-01", "2025-11-01")),
    date_labels = "%b", expand = expansion(mult = .025)
  ) +
  scale_y_continuous(
    trans = scales::pseudo_log_trans(sigma = 1, base = 10), breaks = swp_ticks,
    labels = swp_tick_labels, expand = expansion(mult = c(.025, .11))
  ) +
  coord_cartesian(xlim = c(swp_start, swp_end), ylim = c(-160000, 0)) +
  labs(x = NULL, y = "Measured soil water potential (kPa)") +
  study_theme(9) +
  theme(
    axis.title = element_text(size = 9, face = "bold"),
    legend.box = "vertical",
    legend.text = element_text(size = 8),
    legend.spacing.y = grid::unit(.4, "mm"),
    legend.margin = margin(0, 0, 0, 0),
    panel.spacing = grid::unit(4, "mm"),
    plot.margin = margin(4, 5, 3, 5)
  ) +
  guides(
    colour = guide_legend(order = 1, override.aes = list(linetype = "solid")),
    linetype = guide_legend(order = 2, override.aes = list(colour = "#333333"))
  )

# Save the supplementary figure ----

ggsave(
  file.path(build, "si", "fig_s2.pdf"),
  swp_plot,
  width = 169,
  height = 88,
  units = "mm",
  device = grDevices::cairo_pdf,
  bg = "white"
)
