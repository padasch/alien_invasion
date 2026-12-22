# Figure S3. Robinia growth, vitality and spring phenology.
# Inputs: Run scripts/01_prepare.R first.
# Run from the project root in a fresh R session or use run_all.R.

source("scripts/setup.R", local = TRUE)

source("scripts/functions/plant_series.R", local = TRUE)

write_csv(s3_time, file.path(data_dir, "s3_robinia_trajectories.csv"))
write_csv(s3_spring, file.path(data_dir, "s3_robinia_phenology.csv"))
write_csv(cutoffs, file.path(data_dir, "s3_robinia_growth_cutoffs.csv"))

# Figure S3: Robinia in each native stand type ----

robinia_x <- as.Date(c("2025-03-01", "2025-11-15"))
robinia_breaks <- as.Date(c("2025-03-01", "2025-06-01", "2025-09-01", "2025-11-01"))
robinia_plots <- lapply(
  seq_along(c(growth_order, "vitality")),
  function(i) {
    data <- filter(s3_time, metric == c(growth_order, "vitality")[i]) |>
      prepare_legend("native_stand")
    bar_y <- range_for_bar(data)[1]
    plot_trajectory(data) +
      geom_vline(
        xintercept = STUDY_PHASE_BOUNDS,
        linetype = "dotted",
        colour = "grey50",
        linewidth = .25
      ) +
      geom_segment(
        data = STUDY_DROUGHTS,
        aes(x = start, xend = end, y = bar_y, yend = bar_y),
        inherit.aes = FALSE,
        colour = "#E69F00",
        linewidth = .9,
        lineend = "round"
      ) +
      annotate(
        "text",
        x = last_plot_date,
        y = Inf,
        label = paste0("(", letters[i], ")"),
        hjust = 1.25,
        vjust = 1.45,
        fontface = "bold",
        size = 2.9
      ) +
      series_scales(stand_lines, stand_labels, "Native stand") +
      date_axis(robinia_x, robinia_breaks) +
      (if (unique(data$metric) == "vitality") vitality_axis else
        scale_y_continuous(expand = expansion(mult = c(.02, .13)))) +
      labs(x = NULL, y = metric_names[[unique(data$metric)]]) +
      figure_theme()
  }
)

robinia_spring <- plot_phenology(prepare_legend(s3_spring, "native_stand")) +
  annotate(
    "text",
    x = Inf,
    y = Inf,
    label = "(f)",
    hjust = 1.25,
    vjust = 1.45,
    fontface = "bold",
    size = 2.9
  ) +
  series_scales(stand_lines, stand_labels, "Native stand") +
  figure_theme()

save_figure(
  wrap_plots(c(robinia_plots, list(robinia_spring)), ncol = 2, guides = "collect") &
    theme(legend.position = "bottom", legend.box = "vertical"),
  3L,
  169
)
