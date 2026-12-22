# Figure 6 drawing routine. The point coordinates and standard errors come
# from fig_06.R. Each species has a separate panel on the same axes.

group_colours <- c(`without-robinia` = "#75462E", `with-robinia` = "#62428C")
x_limits <- c(-.65, 23.25)

drought_trajectory <- function(points, dates, y_label, y_breaks, y_limits) {

  # Number the six stages and check the plotted range ----

  points <- points |>
    mutate(
      species_name = factor(STUDY_SPECIES_LABELS[species], levels = unname(STUDY_SPECIES_LABELS)),
      # Use labels 1 to 3 for the first drought and 4 to 6 for the second.
      visit = stage_order + if_else(drought == "D2", 3L, 0L),
      drought = factor(drought, levels = c("D1", "D2")),
      robinia = factor(robinia, levels = names(group_colours))
    )

  expected_dates <- select(dates, drought, stage_order, response_date, swc_date)
  plotted_dates <- select(points, drought, stage_order, response_date, swc_date)

  stopifnot(
    nrow(points) == 24L,
    !anyNA(points[c("species_name", "robinia", "drought")]),
    all(count(points, species, robinia, visit)$n == 1L),
    all(count(points, species, robinia)$n == 6L),
    setequal(points$visit, 1:6),
    setequal(plotted_dates, expected_dates),
    all(is.finite(points$response_se)), all(points$response_se >= 0),
    all(is.finite(points$swc_se)), all(points$swc_se >= 0),
    all(points$swc_mean - points$swc_se >= x_limits[1]),
    all(points$swc_mean + points$swc_se <= x_limits[2]),
    all(points$response_mean - points$response_se >= y_limits[1]),
    all(points$response_mean + points$response_se <= y_limits[2])
  )


  # Connect successive measurements in each Robinia group ----

  # Use the panel dimensions in millimetres to shorten each arrow at both
  # ends. This leaves room for the numbered symbols at their measured means.
  arrows <- points |>
    group_by(species_name, robinia) |>
    arrange(visit, .by_group = TRUE) |>
    mutate(
      # Find the following observation within the same species and Robinia group.
      next_visit = lead(visit),
      dx = lead(swc_mean) - swc_mean,
      dy = lead(response_mean) - response_mean
    ) |>
    # The sixth point has no following point, so it ends the last arrow.
    filter(!is.na(next_visit)) |>
    ungroup() |>
    mutate(
      # Convert the horizontal and vertical differences to distances on the page.
      distance_mm = sqrt((70.4 * dx / diff(x_limits))^2 + (60.6 * dy / diff(y_limits))^2),
      # Stop the arrow before the middle of the marker, even for very short steps.
      inset = pmin(.30, 2.65 / distance_mm),
      x_start = swc_mean + dx * inset,
      y_start = response_mean + dy * inset,
      x_end = swc_mean + dx * (1 - inset),
      y_end = response_mean + dy * (1 - inset)
    )

  stopifnot(
    nrow(arrows) == 20L,
    all(arrows$next_visit == arrows$visit + 1L),
    sum(arrows$visit == 3L & arrows$next_visit == 4L) == 4L,
    all(arrows$distance_mm > 0)
  )


  # Draw a horizontal SWC bar and a vertical QY bar at each mean ----

  uncertainty_bars <- function(data) {
    list(
      geom_segment(
        data = data,
        aes(x = swc_mean - swc_se, xend = swc_mean + swc_se, yend = response_mean),
        linetype = "dotted", linewidth = .44, alpha = .8, show.legend = FALSE
      ),
      geom_segment(
        data = data,
        aes(y = response_mean - response_se, yend = response_mean + response_se, xend = swc_mean),
        linetype = "dotted", linewidth = .44, alpha = .8, show.legend = FALSE
      )
    )
  }


  # Overlay the two droughts and label their stages ----

  # Fill the first drought symbols with the colour of the Robinia treatment.
  first_drought <- points |>
    filter(drought == "D1") |>
    mutate(fill_key = as.character(robinia))

  # Use a separate fill key for the open second-drought symbols.
  second_drought <- points |>
    filter(drought == "D2") |>
    mutate(fill_key = "D2")

  tags <- tibble(species_name = levels(points$species_name), tag = c("(a)", "(b)"))

  figure <- ggplot(points, aes(swc_mean, response_mean, colour = robinia)) +
    uncertainty_bars(first_drought) +
    uncertainty_bars(second_drought) +
    geom_point(
      data = first_drought, aes(shape = drought, fill = fill_key),
      size = 4.2, stroke = .65, show.legend = TRUE
    ) +
    geom_text(
      data = first_drought, aes(label = visit),
      colour = "white", size = 2.65, fontface = "bold", show.legend = FALSE
    ) +
    geom_point(
      data = second_drought, aes(shape = drought, fill = fill_key),
      size = 4.2, stroke = .65, show.legend = FALSE
    ) +
    geom_text(
      data = second_drought, aes(label = visit),
      colour = "#222222", size = 2.65, fontface = "bold", show.legend = FALSE
    ) +
    geom_text(
      data = tags, aes(label = tag), x = Inf, y = Inf, inherit.aes = FALSE,
      hjust = 1.14, vjust = 1.4, fontface = "bold", size = 3.2
    ) +
    geom_segment(
      data = arrows, aes(x = x_start, xend = x_end, y = y_start, yend = y_end),
      arrow = grid::arrow(angle = 25, length = grid::unit(1.3, "mm"), type = "closed"),
      linewidth = .5, alpha = .78, show.legend = FALSE
    ) +
    facet_wrap(vars(species_name), nrow = 1)


  # Use common axes and legends for the species panels ----

  figure +
    scale_colour_manual(values = group_colours, labels = STUDY_ROBINIA_LABELS, name = NULL) +
    scale_shape_manual(
      values = c(D1 = 21, D2 = 23),
      labels = c(D1 = "D1 (1–3)", D2 = "D2 (4–6)"), name = NULL
    ) +
    scale_fill_manual(values = c(group_colours, D2 = "white"), guide = "none") +
    guides(
      colour = guide_legend(order = 1, override.aes = list(shape = 21, fill = unname(group_colours))),
      shape = guide_legend(order = 2, override.aes = list(colour = "#222222", fill = c("#222222", "white")))
    ) +
    scale_x_continuous("Soil water content (%)", breaks = c(0, 5, 10, 15, 20), minor_breaks = NULL) +
    scale_y_continuous(y_label, breaks = y_breaks, minor_breaks = NULL) +
    coord_cartesian(xlim = x_limits, ylim = y_limits, expand = FALSE) +
    labs(caption = "Before drought: 1 & 4        During drought: 2 & 5        After drought: 3 & 6") +
    study_theme(9) +
    theme(
      legend.box = "horizontal",
      legend.key.width = grid::unit(4.5, "mm"),
      legend.key.height = grid::unit(4.5, "mm"),
      legend.text = element_text(size = 8),
      legend.margin = margin(0, 0, 0, 0),
      legend.box.margin = margin(3, 0, 0, 0),
      plot.caption = element_text(size = 8, hjust = .5, margin = margin(t = 3)),
      plot.caption.position = "plot",
      plot.margin = margin(4, 5, 3, 4)
    )
}
