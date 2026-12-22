# Settings shared by the manuscript figures. Source after loading ggplot2 and dplyr.

# Treatment encodings and species labels ----

STUDY_EFFECT_COLOURS <- c(
  culture = "#1B9E77",
  precipitation = "#D95F02",
  robinia = "#7570B3"
)
STUDY_PRECIP_COLOURS <- c(control = "#4F6674", drought = "#D65F5F")
STUDY_STAND_LINES <- c(mono = "solid", mixed = "42")

STUDY_SPECIES_LABELS <- c(fagus = "Beech", quercus = "Oak")
STUDY_SHOOT_EFFECT_LABELS <- c(
  biomass_inc_t0_g = "Est. shoot increment",
  biomass_inc_phase_pct = "Est. shoot incr. rel."
)
STUDY_MEASURED_BIOMASS_LABELS <- c(
  shoot_biomass = "Measured shoot biomass",
  root_biomass = "Measured root biomass"
)
STUDY_ROBINIA_LABELS <- c(
  `without-robinia` = "Without Robinia",
  `with-robinia` = "With Robinia"
)


# Growing-season phases and drought windows ----

STUDY_PHASE_BOUNDS <- as.Date(c("2025-06-20", "2025-09-01"))
STUDY_X_LIMITS <- as.Date(c("2025-03-01", "2025-12-31"))
STUDY_X_BREAKS <- as.Date(c("2025-03-01", "2025-06-01", "2025-09-01", "2025-12-01"))

STUDY_DROUGHTS <- tibble(
  label = c("D1", "D2"),
  start = as.Date(c("2025-06-20", "2025-08-05")),
  end = as.Date(c("2025-07-02", "2025-08-19"))
) |>
  mutate(mid = start + as.numeric(end - start) / 2)

study_phase <- function(date) {
  date <- as.Date(date)

  # A measurement on a boundary closes the preceding growth phase.
  phase <- ifelse(
    date <= STUDY_PHASE_BOUNDS[1], "Spring",
    ifelse(date <= STUDY_PHASE_BOUNDS[2], "Summer", "Autumn")
  )
  factor(phase, levels = c("Spring", "Summer", "Autumn"))
}


# Manuscript figure theme and export size ----

STUDY_MAX_WIDTH_MM <- 170
STUDY_DPI <- 300

# Use a common font size, border and horizontal guides throughout the figures.
study_theme <- function(base_size = 9) {
  theme_classic(base_size = base_size) +
    theme(
      text = element_text(colour = "#222222"),
      axis.text = element_text(colour = "#222222", size = max(8, base_size - 1)),
      panel.border = element_rect(fill = NA, colour = "grey55", linewidth = .3),
      panel.grid.major.y = element_line(colour = "grey90", linewidth = .25),
      panel.grid.minor = element_blank(),
      strip.background = element_blank(),
      strip.background.x = element_blank(),
      strip.background.y = element_blank(),
      strip.text = element_text(face = "bold", size = 10),
      legend.position = "bottom",
      legend.box = "vertical",
      panel.spacing = grid::unit(5, "mm"),
      plot.margin = margin(8, 10, 8, 8)
    )
}

# Check the dimensions before saving the raster image.
study_save_png <- function(plot, path, height_mm, width_mm = STUDY_MAX_WIDTH_MM, dpi = STUDY_DPI) {
  stopifnot(width_mm > 0, width_mm <= STUDY_MAX_WIDTH_MM, height_mm > 0)

  ggsave(
    path, plot,
    width = width_mm, height = height_mm, units = "mm",
    dpi = dpi, bg = "white"
  )
}

# Use the native PDF renderer on macOS and Cairo on other systems.
pdf_device <- if (capabilities("aqua")) {
  function(filename, ...) grDevices::quartz(type = "pdf", file = filename, family = "Arial", ...)
} else {
  grDevices::cairo_pdf
}
