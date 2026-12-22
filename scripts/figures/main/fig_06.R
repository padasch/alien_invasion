# Figure 6. Quantum yield and soil water through two droughts.
# Inputs: Cleaned tree, container, quantum yield and soil water records.
# Run from the project root in a fresh R session or use run_all.R.

source("scripts/setup.R", local = TRUE)

source("scripts/functions/trajectory.R", local = TRUE)

# Read the planting records to identify the trees sharing each container.
containers <- read_clean("meta_box") |>
  select(boxlabel, robinia, precipitation, culture)

native_trees <- read_clean("meta_tree") |>
  select(tree_id, species, boxlabel) |>
  filter(species %in% names(STUDY_SPECIES_LABELS)) |>
  left_join(containers, by = "boxlabel", relationship = "many-to-one")

# Keep each tree's measured quantum yield and its treatment information.
qy <- read_clean("tree_quantum_yield") |>
  filter(is.finite(qy)) |>
  inner_join(native_trees, by = "tree_id", relationship = "many-to-one")

# Keep one soil water reading per container and date.
swc <- read_clean("box_soilwater") |>
  filter(is.finite(swc))

stopifnot(
  !anyDuplicated(qy[c("tree_id", "date")]),
  !anyDuplicated(swc[c("boxlabel", "date")])
)


# Pair the three stages within each drought ----

# Use the measured dates. For D1, the first QY reading after drought end
# (3 July) is paired with the SWC reading from 2 July.
dates <- tibble::tribble(
  ~drought, ~stage_order, ~response_date, ~swc_date,
  "D1",     1L,           "2025-06-18",   "2025-06-20",
  "D1",     2L,           "2025-07-03",   "2025-07-02",
  "D1",     3L,           "2025-07-17",   "2025-07-17",
  "D2",     1L,           "2025-07-31",   "2025-07-31",
  "D2",     2L,           "2025-08-14",   "2025-08-14",
  "D2",     3L,           "2025-08-29",   "2025-08-28"
) |>
  mutate(response_date = as.Date(response_date), swc_date = as.Date(swc_date))

# Follow the same trees at all three stages of a drought. A tree can
# contribute to D1 even if it has an incomplete series in D2, and vice versa.
paired <- qy |>
  inner_join(dates, by = c("date" = "response_date"), relationship = "many-to-one") |>
  rename(response_date = date) |>
  inner_join(
    select(swc, boxlabel, date, swc),
    by = c("boxlabel", "swc_date" = "date"),
    relationship = "many-to-one"
  ) |>
  # Drop incomplete sets of three paired measurements within each drought.
  filter(n_distinct(stage_order) == 3L, .by = c(drought, tree_id))


# Average quantum yield within each container ----

# Each combination of these fields identifies one of the 24 plotted points.
point_groups <- c("species", "robinia", "drought", "stage_order", "response_date", "swc_date")
container_values <- paired |>
  summarise(
    # Average the available trees of this species inside one container.
    container_qy = mean(qy),
    container_swc = first(swc),  # One recorded SWC per container and date.
    trees = n(),
    .by = c(all_of(point_groups), boxlabel, precipitation, culture)
  )


# Average the containers and save the plotted points ----

# Each container supplies one QY mean and one SWC reading. Both standard
# errors use the variation among those containers at that stage.
points <- container_values |>
  summarise(
    response_mean = mean(container_qy),
    # Use the number of containers in the denominator for both axes.
    response_se = sd(container_qy) / sqrt(n()),
    swc_mean = mean(container_swc),
    swc_se = sd(container_swc) / sqrt(n()),
    # Save both sample sizes so the individual trees and containers can be checked.
    paired_trees = sum(trees),
    containers = n(),
    # Count the precipitation and stand combinations represented at this point.
    groups = n_distinct(precipitation, culture),
    .by = all_of(point_groups)
  ) |>
  arrange(species, robinia, drought, stage_order)

# Check that monoculture and mixed stands occur under both precipitation treatments.
stopifnot(all(points$groups == 4L))
write_csv(points, file.path(build, "data", "fig6_points.csv"))


# Draw one trajectory panel per species ----

figure <- drought_trajectory(
  points, dates,
  y_label = "Quantum yield (Fv/Fm)",
  y_breaks = seq(.2, .8, .2),
  y_limits = c(.115, .87)
)

ggsave(
  file.path(build, "main", "fig6_swc_qy_droughts.pdf"), figure,
  device = pdf_device, width = 158, height = 89, units = "mm", bg = "white"
)
