# Common labels and export settings for the two harvest figures, S4 and S7.

precipitation_labels <- c(control = "Normal precipitation", drought = "Precipitation exclusion")
precipitation_colours <- STUDY_PRECIP_COLOURS

species_factor <- function(x) factor(x, names(STUDY_SPECIES_LABELS), STUDY_SPECIES_LABELS)
robinia_factor <- function(x) factor(x, names(STUDY_ROBINIA_LABELS), STUDY_ROBINIA_LABELS)

export_pdf <- function(p, number, height_mm) {
  ggsave(
    file.path(figure_dir, sprintf("fig_s%d.pdf", number)),
    p,
    width = 169,
    height = height_mm,
    units = "mm",
    device = grDevices::cairo_pdf,
    bg = "white"
  )
}

check_panels <- function(p, n) stopifnot(nrow(ggplot_build(p)$layout$layout) == n)
