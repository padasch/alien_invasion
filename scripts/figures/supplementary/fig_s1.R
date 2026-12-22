# Figure S1. Measurement schedule.
# Inputs: Run scripts/01_prepare.R first.
# Run from the project root in a fresh R session or use run_all.R.

source("scripts/setup.R", local = TRUE)

source("scripts/functions/observations.R", local = TRUE)

first_day <- as.Date("2025-04-01")

# A date with at least one measurement contributes one mark to the schedule.
visits <- function(data, value, label, day = "date") {
  tibble(schedule_label = label, date = data[[day]][is.finite(data[[value]])]) |>
    distinct()
}

# The harvest on 10 December is recorded in the field protocol; the biomass
# sheet lists trees and masses, with no date column.
harvest <- tibble(schedule_label = "Harvested biomass", date = as.Date("2025-12-10"))
growth <- read_observed("tree_growth")
canopy <- read_observed("tree_senescence")

dates <- bind_rows(
  visits(
    read_observed("tree_phenology_transitions"),
    "doy",
    "Spring phenology",
    "stage_date"
  ),
  visits(growth, "height", "Height"),
  visits(growth, "diameter", "Diameter"),
  visits(read_observed("tree_chlorophyll"), "chl", "Chlorophyll"),
  visits(canopy, "chlavg", "Chlorophyll"),
  visits(read_observed("tree_quantum_yield"), "qy", "Quantum yield"),
  visits(read_observed("tree_condition"), "condition", "Vitality"),
  visits(canopy, "remaining_green", "Senescence (%)"),
  harvest,
  visits(
    read_clean("box_soilwater"),
    "swc",
    "Soil water content"
  )
) |>
  filter(date >= first_day) |>
  distinct() |>
  arrange(schedule_label, date)

positions <- rev(c(
  "Spring phenology",
  "Height",
  "Diameter",
  "Chlorophyll",
  "Quantum yield",
  "Vitality",
  "Senescence (%)",
  "Harvested biomass",
  "Soil water content",
  "Natural droughts"
))

# Group nearby dates into measurement rounds ----

# Adjacent dates <=3 days apart belong to one measurement round. Rounding
# the median up at half days reproduces the schedule's calendar-day labels.
rounds <- dates |>
  group_by(schedule_label) |>
  mutate(round = cumsum(c(TRUE, diff(date) > 3))) |>
  group_by(schedule_label, round) |>
  summarise(
    date = as.Date(floor(median(as.numeric(date)) + .5), origin = "1970-01-01"),
    .groups = "drop"
  ) |>
  mutate(row = match(schedule_label, positions))

stopifnot(!anyNA(rounds$row), !anyDuplicated(rounds[c("schedule_label", "date")]))

save_data(select(rounds, schedule_label, date), "s1_measurement_rounds")

# Set up the calendar rows and month labels ----

# Use the same display window across the measurement rows.
start <- first_day - 2
end <- as.Date("2025-12-15")

month_starts <- seq.Date(
  first_day,
  as.Date(format(end, "%Y-%m-01")),
  by = "month"
)
month_centres <- month_starts + floor(as.numeric(c(month_starts[-1L], end) - month_starts) / 2)

row_guides <- seq_along(positions)
shade <- tibble(row = row_guides[row_guides %% 2L == 0L])
droughts <- mutate(STUDY_DROUGHTS, row = match("Natural droughts", positions))

# Draw the measurement schedule ----

# Place the measurement dates in rows and add the drought windows.
schedule <- ggplot(rounds, aes(date, row)) +
  geom_rect(
    data = shade,
    aes(ymin = row - .5, ymax = row + .5),
    xmin = start,
    xmax = end,
    inherit.aes = FALSE,
    fill = "#F5F7F8"
  ) +
  geom_vline(xintercept = month_starts, colour = "#DCE2E6", linewidth = .3) +
  geom_point(colour = "#4F6674", size = 1.55) +
  geom_segment(
    data = droughts,
    aes(x = start, xend = end, y = row - .10, yend = row - .10),
    inherit.aes = FALSE,
    colour = "#E69F00",
    linewidth = 1.5,
    lineend = "round"
  ) +
  geom_text(
    data = droughts,
    aes(mid, row + .23, label = label),
    inherit.aes = FALSE,
    colour = "#785100",
    size = 2.7,
    fontface = "bold"
  ) +
  scale_x_date(
    limits = c(start, end),
    breaks = month_centres,
    labels = format(month_starts, "%b"),
    position = "top",
    expand = expansion(add = 0)
  ) +
  scale_y_continuous(
    limits = c(.5, length(positions) + .5),
    breaks = row_guides,
    labels = positions,
    expand = expansion(add = 0)
  ) +
  labs(x = NULL, y = NULL) +
  study_theme(9) +
  theme(
    panel.grid = element_blank(),
    panel.border = element_blank(),
    axis.line = element_blank(),
    axis.ticks = element_blank(),
    axis.text.x.top = element_text(
      size = 8.5, face = "bold",
      colour = "#222222", margin = margin(b = 5)
    ),
    axis.text.y = element_text(size = 8.5, colour = "#222222", margin = margin(r = 7)),
    plot.margin = margin(6, 6, 5, 5)
  )

# Check and save Figure S1 ----

built <- ggplot_build(schedule)
stopifnot(nrow(built$data[[3L]]) == nrow(rounds), nrow(built$data[[4L]]) == 2L)

ggsave(
  file.path(figure_dir, "fig_s1.pdf"),
  schedule,
  device = grDevices::cairo_pdf,
  width = 169,
  height = 90,
  units = "mm",
  bg = "white"
)
