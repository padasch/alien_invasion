# Set the heatmap column order ----

# Both treatment heatmaps use the same column order and abbreviations.
heatmap_columns <- c(
  robinia = "Robinia\naddition",
  precipitation = "Precipitation\nexclusion",
  culture = "Mixed\nstand",
  robinia_precipitation = "Rob. ×\nPrec.",
  robinia_culture = "Rob. ×\nStand",
  precipitation_culture = "Prec. ×\nStand",
  robinia_precipitation_culture = "Rob. ×\nPrec. ×\nStand"
)


plant_overall <- read_table_file(tables, "plant_overall", "Run scripts/models/03_plants.R.")
