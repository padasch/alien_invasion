# Figure 4. Overall effects on plant responses.
# Inputs: Run scripts/models/03_plants.R first.
# Run from the project root in a fresh R session or use run_all.R.

source("scripts/setup.R", local = TRUE)

source("scripts/functions/heatmap.R", local = TRUE)

# Fig. 4: one labelled cell per trait and treatment effect. Oak canopy and autumn
# chlorophyll were not measured; the two missing rows are drawn in grey.

# Arrange species, treatments and traits ----

# Use the same trait labels in the beech and oak rows.
trait_labels <- c(
  STUDY_SHOOT_EFFECT_LABELS,
  STUDY_MEASURED_BIOMASS_LABELS,
  root_shoot_biomass = "RS Ratio",
  qy = "Quantum yield",
  chl = "Chlorophyll",
  condition = "Vitality",
  leafout = "Leaf-out",
  remaining_green = "Senescence (%)",
  chlavg = "Senescence (Chl)"
)
fig4_traits <- unname(trait_labels)

# Include the two unavailable oak traits to keep both species aligned.
plotted <- expand_grid(
  species = names(STUDY_SPECIES_LABELS),
  response = names(trait_labels),
  term = names(heatmap_columns)
) |>
  left_join(
    plant_overall,
    by = c("species", "response", "term"),
    relationship = "one-to-one"
  ) |>
  mutate(
    label = if_else(kr_excludes_zero, sprintf("%.2f", display_estimate), "", missing = ""),
    panel = paste(
      STUDY_SPECIES_LABELS[species],
      if_else(term %in% names(heatmap_columns)[1:3], "Direct effect", "Interaction effect"),
      sep = ": "
    ),
    panel = factor(panel, unique(panel)),
    x_label = factor(heatmap_columns[term], heatmap_columns),
    trait_label = factor(trait_labels[response], rev(fig4_traits))
  )

panel_keys <- distinct(plotted, species, panel)
stopifnot(
  nrow(plotted) == 154L,
  sum(is.na(plotted$display_estimate)) == 14L,
  all(is.na(plotted$display_estimate) == (plotted$species == "quercus" &
    plotted$response %in% c("remaining_green", "chlavg")))
)

# Locate the boundaries between response groups ----

groups <- c(Growth = 5, Physiology = 3, Phenology = 3)
stopifnot(sum(groups) == length(fig4_traits))

# Mark the boundaries between growth, physiology and phenology.
group_edges <- 1 - c(0, cumsum(groups)) / sum(groups)
separators <- .5 + sum(groups) - head(cumsum(groups), -1L)

# Draw the heatmap ----

# Colour cells by the signed estimate and print the selected labels.
heatmap <- ggplot(plotted, aes(x_label, trait_label, fill = display_estimate)) +
  geom_tile(colour = "white", linewidth = .45) +
  geom_hline(yintercept = separators, colour = "#A6A6A6", linewidth = .23) +
  geom_text(aes(label = label), colour = "#222222", size = 7.7 / ggplot2::.pt) +
  facet_wrap(~panel, ncol = 2, scales = "free_x") +
  scale_fill_gradient2(
    low = "#D65F5F",
    mid = "white",
    high = "#3C6E8F",
    limits = c(-2, 2),
    breaks = c(-2, 0, 2),
    na.value = "grey90",
    name = "Standardised effect",
    guide = guide_colourbar(
      direction = "horizontal",
      title.position = "top",
      title.hjust = .5,
      barwidth = grid::unit(48, "mm"),
      barheight = grid::unit(3, "mm")
    )
  ) +
  scale_x_discrete(expand = expansion(add = .5)) +
  scale_y_discrete(expand = expansion(add = .5), drop = FALSE) +
  labs(x = NULL, y = NULL) +
  study_theme(9) +
  theme(
    panel.grid = element_blank(),
    panel.border = element_blank(),
    axis.line = element_blank(),
    axis.ticks = element_blank(),
    axis.text = element_text(size = 8.2, lineheight = .92),
    axis.text.x = element_text(size = 7.4),
    strip.text = element_blank(),
    panel.spacing = grid::unit(4, "mm"),
    legend.text = element_text(size = 8),
    legend.title = element_text(size = 8.5),
    legend.margin = margin(2, 0, 0, 0),
    plot.margin = margin(3, 3, 3, 2)
  )

# Draw the braces for growth, physiology and phenology ----

# Draw the three group labels outside the trait names using the row boundaries above.
brackets <- function() {
  # Each brace and label uses the same vertical span as its rows in the panel.
  brace_x <- c(.88, .74, .68, .68, .57, .44, .57, .68, .68, .74, .88)
  brace_y <- c(.96, .96, .87, .60, .53, .50, .47, .40, .13, .04, .04)
  label_x <- .22

  marks <- lapply(seq_along(groups), function(i) {
    bottom <- group_edges[i + 1L]
    top <- group_edges[i]
    grid::grobTree(
      grid::xsplineGrob(
        x = brace_x, y = bottom + (top - bottom) * brace_y,
        shape = c(0, 1, 1, 1, 1, 0, 1, 1, 1, 1, 0),
        gp = grid::gpar(col = "#777777", lwd = .65)
      ),
      grid::textGrob(names(groups)[i],
        x = label_x, y = (top + bottom) / 2, rot = 90,
        gp = grid::gpar(col = "#333333", fontsize = 8)
      )
    )
  })
  do.call(grid::grobTree, marks)
}

# Add species and effect headings and save Figure 4 ----

save_layout <- function() {
  # Convert the finished plot to a layout whose rows and columns we can adjust.
  art <- ggplotGrob(heatmap)
  panels <- art$layout[startsWith(art$layout$name, "panel-"), ]
  stopifnot(nrow(panels) == 4L)
  # Find the species panels so the labels line up with their centres.
  panel_rows <- sort(unique(panels$t))
  # Allocate equal width to each of the three direct and four interaction columns.
  art$widths[sort(unique(panels$l))] <- grid::unit(c(3, 4), "null")

  # Place the braces between the species labels and the trait names.
  left_axis <- min(art$layout$l[startsWith(art$layout$name, "axis-l-")])
  bracket_after <- left_axis - 1L
  art <- gtable::gtable_add_cols(art, grid::unit(12, "mm"), pos = bracket_after)
  art <- gtable::gtable_add_grob(
    art,
    rep(list(brackets()), length(panel_rows)),
    t = panel_rows,
    l = bracket_after + 1L,
    name = "trait-group-brackets"
  )
  art <- gtable::gtable_add_cols(art, grid::unit(7, "mm"), pos = left_axis - 1L)
  # Put the species names to the left of the group brackets.
  species_headings <- lapply(STUDY_SPECIES_LABELS[unique(panel_keys$species)], function(name) {
    grid::textGrob(name, x = .25, rot = 90, gp = grid::gpar(fontsize = 10, fontface = "bold"))
  })
  art <- gtable::gtable_add_grob(
    art,
    species_headings,
    t = panel_rows,
    l = left_axis,
    name = "species-heading"
  )

  # Add the treatment headings immediately above the heatmap.
  heading_row <- min(panel_rows)
  panel_cols <- sort(unique(art$layout$l[startsWith(art$layout$name, "panel-")]))
  art <- gtable::gtable_add_rows(art, grid::unit(6, "mm"), pos = heading_row - 1L)
  headings <- lapply(c("Direct effect", "Interaction effect"), function(name) {
    grid::textGrob(name, gp = grid::gpar(fontsize = 10, fontface = "bold"))
  })
  art <- gtable::gtable_add_grob(
    art,
    headings,
    t = heading_row,
    l = panel_cols,
    name = "effect-heading"
  )
  ggsave(
    file.path(build, "main", "fig4_treatment_heatmap.pdf"),
    art,
    device = pdf_device,
    width = 145,
    height = 184,
    units = "mm",
    bg = "white"
  )
}

save_layout()
