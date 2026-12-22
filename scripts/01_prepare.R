# Calculate vitality, green canopy, growth and spring transitions.
# Inputs: Cleaned measurements and tree identifiers in data/clean.
# Run from the project root in a fresh R session or use run_all.R.

source("scripts/setup.R", local = TRUE)

# Derived measurements stay in output so the originals never change.
trees <- read_clean("meta_tree")
write_table <- function(data, name) {
  write_csv(data, file.path(build, "data/observed", paste0(name, ".csv")), na = "")
}

# Foliage vitality and autumn senescence ----

# A field score of 1 means very good condition and 4 means dead. Reverse it
# here so that larger values correspond to greater vitality.
vitality <- read_clean("tree_condition") |>
  transmute(
    tree_id,
    date,
    condition = 5 - score
  ) |>
  arrange(tree_id, date)
write_table(vitality, "tree_condition")

canopy <- read_clean("tree_senescence") |>
  mutate(
    # A fully senesced crown has no green canopy left.
    remaining_green = 100 - percent_senesced,
    # Average the two leaf readings when both are available.
    chlavg = rowMeans(cbind(chl1, chl2), na.rm = TRUE)
  ) |>
  arrange(tree_id, date)

# Tree 197 was completely senesced on 27 October.
stopifnot(identical(
  filter(canopy, tree_id == 197, date == as.Date("2025-10-27"))$remaining_green,
  0
))

write_table(canopy, "tree_senescence")

# Height, diameter and estimated shoot biomass ----

# Diameter (mm) and height (cm) enter the published allometry with diameter in
# centimetres. The 29 August diameter is paired with the 1 September height.
growth <- read_clean("tree_growth") |>
  mutate(
    # Move only this one diameter reading date so it lines up with height.
    date = if_else(
      field == "diameter" & date == as.Date("2025-08-29"),
      as.Date("2025-09-01"),
      date
    )
  ) |>
  # Put height and diameter on the same row for each tree and date.
  pivot_wider(names_from = field, values_from = value) |>
  inner_join(
    select(trees, tree_id, species),
    by = "tree_id",
    relationship = "many-to-one"
  ) |>
  mutate(
    # Apply the species equation after converting millimetres to centimetres.
    shoot_est_g = case_when(
      species == "fagus" ~ .62342 * ((diameter / 10)^2 * height)^.87409,
      species == "quercus" ~ .67311 * ((diameter / 10)^2 * height)^.85202
    ),
    phase = case_when(
      date <= as.Date("2025-06-20") ~ "until June",
      date <= as.Date("2025-09-01") ~ "July-August",
      TRUE ~ "September+"
    )
  ) |>
  arrange(tree_id, date)

# Growth since the first measurement and since each phase began ----

# Each response has its own baseline. Spring begins with each tree's first
# measurement; summer and autumn begin at the last measured size in the prior phase.
phase_start <- function(x, phase) {
  case_when(
    phase == "until June" ~ first(x),
    phase == "July-August" ~ last(x[phase == "until June" & is.finite(x)], default = NA_real_),
    phase == "September+" ~ last(x[phase == "July-August" & is.finite(x)], default = NA_real_)
  )
}

growth <- growth |>
  mutate(
    across(
      c(height, diameter, shoot_est_g),
      list(
        # Subtract the first measured size of this tree.
        inc_t0 = ~ .x - first(.x),
        # Divide by the size at the start of the phase to get a proportional change.
        inc_phase_rel = ~ .x / phase_start(.x, phase) - 1
      )
    ),
    .by = tree_id
  ) |>
  select(-species)

# Tree 648 has a confirmed height of 183 cm on 9 July.
stopifnot(
  !anyDuplicated(growth[c("tree_id", "date")]),
  identical(filter(growth, tree_id == 648, date == as.Date("2025-07-09"))$height, 183)
)

write_table(growth, "tree_growth")

# Spring phenology ----

# Phenology stages must occur in order. Inspect stages backwards: a transition
# recorded after a later stage is excluded, and all other valid stages are kept.
stages <- read_clean("spring_dates")

check_stages <- function(values) {
  for (i in 3:1) {
    # Compare this stage only with the stages that follow it.
    later <- values[(i + 1):4]
    if (!is.na(values[i]) && any(later < values[i], na.rm = TRUE)) values[i] <- as.Date(NA)
  }
  values
}

phenology <- stages |>
  pivot_longer(
    -tree_id,
    names_to = "stage",
    names_prefix = "Stage",
    values_to = "stage_date_raw"
  ) |>
  mutate(stage = as.integer(stage)) |>
  arrange(tree_id, stage) |>
  mutate(
    # Set conflicting dates to missing before calculating day of year.
    stage_date = check_stages(stage_date_raw),
    # Count days from 1 January, starting at 1.
    doy = as.integer(format(stage_date, "%j")),
    stage_order_conflict_nulled = !is.na(stage_date_raw) & is.na(stage_date),
    .by = tree_id
  )

write_table(phenology, "tree_phenology_transitions")
