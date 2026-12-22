# Figure 2. Weather, soil water and treatment effects.
# Inputs: Run scripts/models/02_soil_water.R. Use data/clean/weather_daily.csv for panel (a).
# Run from the project root in a fresh R session or use run_all.R.

source("scripts/setup.R", local = TRUE)
source("scripts/functions/weather.R", local = TRUE)

data_dir <- file.path(build, "data/water")
droughts <- transmute(STUDY_DROUGHTS, event = label, start, end, middle = mid)

# The weather panel uses observations. The other panels use fitted SWC.
climate <- read_weather()
swc <- read_table_file(data_dir, "swc_trajectories", "Run scripts/models/02_soil_water.R.")

# The forest plot uses one row per treatment and period.
period_effects <- read_table_file(data_dir, "period_effects", "Run scripts/models/02_soil_water.R.")

drought_period <- function(date) {
  case_when(
    # Count both the start and end date in each drought window.
    between(date, droughts$start[1], droughts$end[1]) ~ "D1",
    between(date, droughts$start[2], droughts$end[2]) ~ "D2",
    TRUE ~ "Non-drought"
  )
}

# Summarise rainfall and temperature during each drought ----

# Count both endpoints and include rain-free days in mean daily precipitation.
drought_climate <- climate |>
  mutate(event = drought_period(date)) |>
  filter(event != "Non-drought") |>
  summarise(
    start = min(date),
    end = max(date),
    days = n(),
    rainfall_mm = sum(precip_mm),
    mean_rainfall_mm_day = mean(precip_mm),
    mean_air_temp_c = mean(air_temp),
    min_daily_mean_air_temp_c = min(air_temp),
    .by = event
  )

stopifnot(identical(drought_climate$days, as.integer(droughts$end - droughts$start) + 1L))
write_csv(drought_climate, file.path(data_dir, "drought_weather.csv"))

# Prepare the data and shared axis limits ----

# Use the same treatment order as in the plant figures.
treatment_labels <- c(
  robinia = "Robinia addition", precipitation = "Precipitation exclusion",
  culture = "Mixed stand"
)
periods <- c("Other measured dates", "Drought dates (D1/D2)")
period_colours <- setNames(c("#32373B", "#BD7100"), periods)
effect_data <- period_effects |>
  filter(treatment %in% names(treatment_labels)) |>
  mutate(period = factor(period, levels = periods))

# Draw overlapping groups in the same order as the manuscript legend artwork.
swc <- mutate(swc, across(c(precipitation, culture), as.character))
date_limits <- range(climate$date) + c(-2, 2)
date_breaks <- as.Date(c("2025-03-01", "2025-05-01", "2025-07-01", "2025-09-01", "2025-11-01"))
swc_limits <- c(-1.8, 27.2)
drought_colour <- unname(period_colours[2])
timeline_label_y <- 32.5
timeline_label_size <- 2.7
temperature_colour <- "#AE482C"
precipitation_colour <- "#5286A3"
stopifnot(all(swc$lower > swc_limits[1]), all(swc$upper < swc_limits[2]))

# Set the typography, legends and seasonal markers shared by panels ----

base_theme <- theme_classic(base_size = 9) +
  theme(
    text = element_text(colour = "#222222"),
    axis.text = element_text(size = 8, colour = "#32373B"),
    axis.title = element_text(size = 8.5),
    axis.line = element_blank(),
    axis.ticks = element_blank(),
    panel.border = element_rect(colour = "#B6B6B6", fill = NA, linewidth = .28),
    panel.grid.major.y = element_line(colour = "#EAEAEA", linewidth = .23),
    strip.background = element_blank(),
    strip.text = element_text(size = 9, face = "bold"),
    legend.position = "bottom",
    legend.title = element_blank(),
    legend.text = element_text(size = 8),
    legend.key.width = grid::unit(6, "mm"),
    legend.margin = margin(0, 0, 0, 0),
    legend.box.spacing = grid::unit(1.2, "mm"),
    panel.spacing = grid::unit(3.5, "mm"),
    plot.margin = margin(2.5, 3, 2, 3, unit = "mm")
  )

treatment_legend_theme <- theme(
  legend.title = element_text(size = 8.5, face = "bold"),
  legend.text = element_text(size = 8.5),
  legend.key.width = grid::unit(10, "mm"),
  legend.spacing.y = grid::unit(1.2, "mm")
)

legend_linewidth <- 1.6
date_axis <- scale_x_date(
  limits = date_limits, breaks = date_breaks,
  date_labels = "%b",
  expand = expansion(mult = 0)
)
hide_dates <- theme(
  axis.text.x = element_blank(),
  plot.margin = margin(2, 3, 0.8, 3, unit = "mm")
)
drought_band <- geom_rect(
  data = droughts, aes(xmin = start, xmax = end, ymin = -Inf, ymax = Inf),
  inherit.aes = FALSE, fill = "#FFF0D7"
)
stacked_phase_lines <- geom_vline(
  xintercept = STUDY_PHASE_BOUNDS, colour = "#626262",
  linetype = "dotted",
  linewidth = .55
)

phase_labels <- tibble(
  phase = c("Spring", "Summer", "Autumn"),
  start = c(min(climate$date), droughts$end[droughts$event == "D1"], STUDY_PHASE_BOUNDS[2]),
  end = c(STUDY_PHASE_BOUNDS[1], droughts$start[droughts$event == "D2"], max(climate$date)),
  date = start + (end - start) / 2
)

panel_heading <- function(title) {
  list(labs(title = title), theme(
    plot.title.position = "plot",
    plot.title = element_text(size = 9.5, face = "bold", margin = margin(b = 4))
  ))
}

# Panel a: daily temperature and precipitation ----

# The right-hand axis converts the scaled rainfall bars back to millimetres.
rain_scale <- 2 / 3
climate_panel <- ggplot() +
  drought_band +
  geom_col(
    data = climate, aes(x = date, y = precip_mm * rain_scale, colour = "Precipitation"),
    fill = precipitation_colour, linetype = 0, width = .78, key_glyph = "path"
  ) +
  stacked_phase_lines +
  geom_line(
    data = climate, aes(x = date, y = air_temp, colour = "Air temperature"),
    linewidth = .46
  ) +
  geom_segment(
    data = droughts, aes(x = start, xend = end, y = 29.1, yend = 29.1),
    colour = drought_colour, linewidth = 1.25, lineend = "butt"
  ) +
  scale_y_continuous(
    breaks = c(0, 10, 20, 30),
    sec.axis = sec_axis(~ . / rain_scale, name = "Precipitation (mm)", breaks = c(0, 15, 30, 45))
  ) +
  labs(y = "Air temperature (°C)") +
  scale_colour_manual(
    name = "Climate:",
    values = c("Air temperature" = temperature_colour, "Precipitation" = precipitation_colour),
    breaks = c("Air temperature", "Precipitation")
  ) +
  geom_text(
    data = droughts, aes(x = middle, label = event), inherit.aes = FALSE,
    y = timeline_label_y, size = timeline_label_size, fontface = "bold",
    colour = drought_colour
  ) +
  date_axis +
  coord_cartesian(ylim = c(0, 35), expand = FALSE) +
  labs(x = NULL) +
  base_theme +
  hide_dates +
  geom_text(
    data = phase_labels, aes(x = date, label = phase), inherit.aes = FALSE,
    y = timeline_label_y, size = timeline_label_size, fontface = "bold",
    colour = "#32373B"
  ) +
  guides(colour = guide_legend(
    nrow = 1,
    override.aes = list(linetype = "solid", linewidth = legend_linewidth)
  )) +
  treatment_legend_theme +
  theme(
    axis.text.x = element_text(margin = margin(t = 2)),
    axis.ticks.x = element_line(colour = "#8C8C8C", linewidth = .28),
    axis.ticks.length.x = grid::unit(1.2, "mm")
  ) +
  panel_heading("(a) Air temperature and precipitation")

# Panels b and c: fitted SWC trajectories without and with Robinia ----

# Each panel shows the four precipitation-by-stand treatment combinations.
stacked_water <- function(group, heading) {
  ggplot(
    filter(swc, robinia == group),
    aes(
      measurement_date, estimate,
      colour = precipitation,
      linetype = culture,
      group = interaction(precipitation, culture)
    )
  ) +
    drought_band +
    stacked_phase_lines +
    geom_hline(yintercept = 0, colour = "#BBBBBB", linewidth = .27) +
    geom_ribbon(
      aes(ymin = lower, ymax = upper, fill = precipitation),
      colour = NA,
      alpha = .15, show.legend = FALSE
    ) +
    geom_line(linewidth = .55) +
    date_axis +
    scale_y_continuous(breaks = c(0, 10, 20)) +
    coord_cartesian(ylim = c(0, swc_limits[2]), expand = FALSE) +
    scale_colour_manual(
      values = STUDY_PRECIP_COLOURS, breaks = names(STUDY_PRECIP_COLOURS),
      labels = c("Control", "Exclusion")
    ) +
    scale_fill_manual(values = STUDY_PRECIP_COLOURS, guide = "none") +
    scale_linetype_manual(
      values = STUDY_STAND_LINES, breaks = names(STUDY_STAND_LINES),
      labels = c("Mono", "Mixed")
    ) +
    labs(x = NULL, y = "SWC (%)") +
    base_theme +
    guides(
      colour = guide_legend(
        title = "Precipitation treatment:", order = 1, nrow = 1,
        override.aes = list(linetype = "solid", linewidth = legend_linewidth)
      ),
      linetype = guide_legend(
        title = "Stand treatment:", order = 2, nrow = 1,
        override.aes = list(colour = "#32373B", linewidth = legend_linewidth)
      )
    ) +
    panel_heading(heading)
}

# Draw the no-Robinia panel first, followed by the panel with Robinia.
water_without <- stacked_water("without-robinia", "(b) Soil water content - without Robinia")
water_with <- stacked_water("with-robinia", "(c) Soil water content - with Robinia")

# Panel d: compare drought and non-drought treatment effects ----

effect_data <- effect_data |>
  mutate(row = match(treatment, rev(names(treatment_labels))))

effect_theme <- base_theme +
  theme(
    panel.grid.major.y = element_blank(),
    panel.grid.major.x = element_line(colour = "#ECECEC", linewidth = .22),
    plot.title = element_text(size = 9.5, face = "bold", margin = margin(b = 5)),
    strip.text = element_text(margin = margin(b = 4)),
    legend.margin = margin(1, 0, 0, 0)
  )
effect_y <- scale_y_continuous(
  breaks = 1:3, labels = rev(unname(treatment_labels)),
  limits = c(.5, 3.5), expand = expansion(mult = 0)
)
effect_rows <- geom_hline(yintercept = c(1.5, 2.5), colour = "#EAEAEA", linewidth = .25)
period_labels <- c("Non-drought days (n = 16)", "Drought dates (n = 3)")
effect_colours <- scale_colour_manual(
  values = period_colours,
  breaks = periods, labels = period_labels
)

# Express reduction as reference minus treatment, including both signed interval limits.
paired <- ggplot(effect_data, aes(-estimate, row, colour = period)) +
  effect_rows +
  # A point to the right of zero corresponds to a reduction in SWC.
  geom_vline(xintercept = 0, colour = "#EAEAEA", linetype = "solid", linewidth = .34) +
  geom_errorbar(
    aes(xmin = -upper, xmax = -lower, linewidth = period),
    orientation = "y",
    width = .15, show.legend = FALSE
  ) +
  geom_point(aes(shape = period), size = 2.3) +
  scale_linewidth_manual(values = setNames(c(.78, .46), periods), guide = "none") +
  scale_shape_manual(
    values = setNames(c(16, 17), periods), breaks = periods,
    labels = period_labels
  ) +
  effect_colours +
  effect_y +
  scale_x_continuous(
    breaks = c(0, 2, 4, 6), limits = c(-.6, 6),
    expand = expansion(mult = 0)
  ) +
  labs(
    x = "Reduction in % SWC due to treatment", y = NULL,
    colour = "Time window:", shape = "Time window:"
  ) +
  effect_theme +
  treatment_legend_theme +
  panel_heading("(d) Treatment effects by measurement period") +
  theme(panel.grid.major.x = element_blank(), legend.location = "plot")

# Assemble panels and align the two SWC legend rows ----

stacked_gap_with_axis <- theme(plot.margin = margin(4.5, 3, 2, 3, unit = "mm"))
stacked_timeline <- wrap_plots(
  climate_panel,
  water_without +
    hide_dates +
    theme(legend.position = "none", plot.margin = margin(8, 3, .8, 3, unit = "mm")),
  water_with + stacked_gap_with_axis +
    treatment_legend_theme +
    theme(
      axis.text.x = element_text(margin = margin(t = 4)),
      legend.box = "vertical",
      legend.box.just = "left"
    ),
  ncol = 1, heights = c(1.15, 1, 1), guides = "keep"
)
stacked_timeline <- stacked_timeline +
  plot_annotation(theme = theme(plot.margin = margin(0, 0, 0, 0)))

# Share the title, key and label widths across both rows of the SWC legend.
stacked_artwork <- patchworkGrob(stacked_timeline)

# Find the shared legend after combining the panels.
legend_index <- which(stacked_artwork$layout$name == "guide-box-bottom-3")
swc_legend <- stacked_artwork$grobs[[legend_index]]
guide_indices <- which(swc_legend$layout$name == "guides")
swc_guides <- swc_legend$grobs[guide_indices]
guide_widths <- do.call(grid::unit.pmax, lapply(swc_guides, function(guide) guide$widths))
swc_legend$grobs[guide_indices] <- lapply(swc_guides, function(guide) {
  guide$widths <- guide_widths
  guide$vp$width <- sum(guide_widths)
  guide
})
swc_legend$widths[swc_legend$layout$l[guide_indices[1L]]] <- sum(guide_widths)
stacked_artwork$grobs[[legend_index]] <- swc_legend

fig2 <- wrap_elements(full = stacked_artwork) /
  wrap_elements(full = ggplotGrob(paired +
    theme(plot.margin = margin(8.5, 3, 2, 3, unit = "mm")))) +
  plot_layout(heights = c(154, 64))

# Save the manuscript figure ----

ggsave(
  file.path(build, "main", "fig2_climate_swc.pdf"),
  fig2,
  device = grDevices::cairo_pdf,
  width = 136,
  height = 218,
  units = "mm",
  bg = "white"
)
