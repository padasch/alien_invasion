# Figure N1. Soil origin and its interactions with the three treatments.
# Inputs: Run scripts/models/03_plants.R first.
# Run from the project root in a fresh R session or use run_all.R.

source("scripts/setup.R", local = TRUE)

soil_figures <- file.path(build, "si/note_s1")

# Apply the manuscript Figure 4 layout to the soil-origin contrasts.

# Draw the overall soil-effect heatmap (N1) ----

draw_soil_heatmap <- function(heat, limit = 2) {
  panel_letters <- c("(a)", "(b)", "(c)", "(d)")

  heat <- heat |>
    mutate(
      panel = factor(2L * (as.integer(species) - 1L) + 1L + (term != "Soil origin"),
        levels = seq_along(panel_letters), labels = panel_letters
      ),
      label = sub("^\\+", "", label)
    )
  stopifnot(
    nrow(heat) == 176L,
    sum(is.na(heat$estimate)) == 20L,
    max(abs(heat$estimate), na.rm = TRUE) <= limit,
    sum(grepl("^[−-]?[0-9]", heat$label)) == sum(heat$significant, na.rm = TRUE)
  )

  plot <- ggplot(heat, aes(term, response, fill = estimate)) +
    geom_tile(colour = "white", linewidth = .45) +
    geom_text(aes(label = label), colour = "#222222", size = 8.5 / (72.27 / 25.4)) +
    facet_wrap(~panel, ncol = 2, scales = "free_x") +
    scale_fill_gradient2(
      low = "#D65F5F",
      mid = "white",
      high = "#3C6E8F",
      midpoint = 0,
      limits = c(-limit, limit),
      breaks = c(-limit, 0, limit),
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
      strip.text = element_text(size = 9.2, face = "bold", hjust = 0),
      panel.spacing = grid::unit(4, "mm"),
      legend.text = element_text(size = 8),
      legend.title = element_text(size = 8.5),
      legend.margin = margin(2, 0, 0, 0),
      plot.margin = margin(3, 3, 3, 3)
    )

  # Allow one cell width for the direct soil effect and seven for its interactions.
  artwork <- ggplotGrob(plot)
  panels <- artwork$layout[startsWith(artwork$layout$name, "panel-"), ]
  panel_columns <- sort(unique(panels$l))
  # Find the species panels so the labels line up with their centres.
  panel_rows <- sort(unique(panels$t))
  stopifnot(length(panel_columns) == 2L, length(panel_rows) == 2L)
  artwork$widths[panel_columns] <- grid::unit(c(1, 7), "null")

  species_column <- min(artwork$layout$l[startsWith(artwork$layout$name, "axis-l-")])
  artwork <- gtable::gtable_add_cols(artwork, grid::unit(7, "mm"), pos = species_column - 1L)
  species_headings <- lapply(levels(heat$species), function(label) {
    grid::textGrob(label, x = .25, rot = 90, gp = grid::gpar(fontsize = 10, fontface = "bold"))
  })
  artwork <- gtable::gtable_add_grob(
    artwork,
    species_headings,
    t = panel_rows,
    l = species_column,
    name = "species-heading"
  )

  # Add the treatment headings immediately above the heatmap.
  heading_row <- min(artwork$layout$t[startsWith(artwork$layout$name, "strip-t-")])
  artwork <- gtable::gtable_add_rows(artwork, grid::unit(6, "mm"), pos = heading_row - 1L)
  effect_headings <- lapply(c("Direct effect", "Interaction effect"), function(label) {
    grid::textGrob(label, gp = grid::gpar(fontsize = 10, fontface = "bold"))
  })
  gtable::gtable_add_grob(
    artwork,
    effect_headings,
    t = heading_row,
    l = panel_columns + 1L,
    clip = "off",
    name = "effect-heading"
  )
}

# Read the overall and date-specific estimates ----

effects <- read_table_file(tables, "soil_plant_effects", "Run scripts/models/03_plants.R.")

# The heatmap uses the season-wide effect for each soil comparison.
overall <- filter(effects, is.na(date))
dated <- filter(effects, !is.na(date))
stopifnot(
  nrow(overall) == 156L,
  nrow(dated) == 896L,
  !anyDuplicated(effects[c("species", "response", "date", "term")]),
  identical(effects$significant, effects$lower > 0 | effects$upper < 0)
)

# Choose treatment and trait labels ----

heat_terms <- c(
  soil_origin = "Soil origin",
  soil_origin_robinia = "Soil ×\nRob.",
  soil_origin_precipitation = "Soil ×\nPrec.",
  soil_origin_culture = "Soil ×\nStand",
  soil_origin_robinia_precipitation = "Soil ×\nRob. ×\nPrec.",
  soil_origin_robinia_culture = "Soil ×\nRob. ×\nStand",
  soil_origin_precipitation_culture = "Soil ×\nPrec. ×\nStand",
  soil_origin_robinia_precipitation_culture = "Soil ×\nRob. ×\nPrec. ×\nStand"
)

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
species_labels <- c(fagus = "Beech", quercus = "Oak")

# Assemble the soil heatmap ----

# Start with every cell so unavailable traits still have a place in the plot.
heat <- expand_grid(
  species = names(species_labels),
  response = names(trait_labels),
  term = names(heat_terms)
) |>
  left_join(
    overall,
    by = c("species", "response", "term"),
    relationship = "one-to-one"
  ) |>
  mutate(
    species = factor(species, levels = names(species_labels), labels = unname(species_labels)),
    response = factor(response, levels = rev(names(trait_labels)), labels = rev(unname(trait_labels))),
    term = factor(term, levels = names(heat_terms), labels = unname(heat_terms)),
    # Separate unavailable estimates from measured effects whose interval includes zero.
    label = case_when(
      is.na(estimate) ~ "—",
      significant ~ sprintf("%.2f", if_else(round(estimate, 2) == 0, 0, estimate)),
      TRUE ~ ""
    )
  )
stopifnot(sum(is.na(heat$estimate)) == 20L)

heatmap <- draw_soil_heatmap(heat)
ggsave(
  file.path(soil_figures, "fig_n1_soil_effects.pdf"),
  heatmap,
  device = pdf_device,
  width = 170,
  height = 184,
  units = "mm",
  bg = "white"
)
