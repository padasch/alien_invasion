# Figure S9. Chlorophyll, vitality and green canopy.
# Inputs: Run scripts/01_prepare.R first.
# Run from the project root in a fresh R session or use run_all.R.

source("scripts/setup.R", local = TRUE)

source("scripts/functions/plant_series.R", local = TRUE)

write_csv(s9_time, file.path(data_dir, "s9_native_physiology.csv"))

s9 <- native_trajectory(
  s9_time,
  physiology_order,
  as.Date(c("2025-06-01", "2025-12-01")),
  as.Date(c("2025-06-01", "2025-08-01", "2025-10-01", "2025-11-01"))
)

# Put vitality on the same 0–100 scale as Robinia in Fig. S3. The other
# response rows keep their own y axes.
s9_facet <- s9$facet
s9$facet <- ggproto(
  NULL,
  s9_facet,
  init_scales = function(layout, x_scale = NULL, y_scale = NULL, params) {
    scales <- FacetGrid$init_scales(layout, x_scale, y_scale, params)
    if (!is.null(y_scale)) {
      # Locate the vitality row by name so rearranging the rows preserves its scale.
      row_scale <- unique(layout$SCALE_Y[layout$metric == "vitality"])
      stopifnot(length(row_scale) == 1L)
      scales$y[[row_scale]] <- vitality_axis$clone()
    }
    scales
  }
)

save_figure(s9, 9L, 150)
