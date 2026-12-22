# Prepare the species-specific model frames from the observations built in stage 1.
# Each row describes one tree at a measurement date, phenological stage or harvest.

# Assemble one dataset per plant response ----

model_inputs <- function() {
  # Use tree IDs to link observations to the treatments assigned to their container.
  container_treatments <- read_observed("meta_box") |>
    select(boxlabel, robinia, precipitation, culture, soil_origin = soiltype)

  # Join tree and container IDs before adding treatment information.
  metadata <- read_observed("meta_tree") |>
    select(tree_id, species, boxlabel) |>
    left_join(container_treatments, by = "boxlabel", relationship = "many-to-one") |>
    filter(species %in% c("fagus", "quercus")) |>
    mutate(
      # The first part of the container name identifies its block.
      block = sub("-.*", "", boxlabel),
      # Removing the final container code leaves the roof identifier.
      roof_group = sub("-c[0-9]+$", "", boxlabel)
    )
  stopifnot(!anyNA(metadata), !anyDuplicated(metadata$tree_id))

  growth <- read_observed("tree_growth") |>
    # March supplies initial tree size. Model changes begin at the next measurement.
    filter(date > min(date)) |>
    transmute(
      tree_id,
      date,
      height,
      diameter,
      height_inc_t0,
      diameter_inc_t0,
      height_inc_phase_pct = 100 * height_inc_phase_rel,
      diameter_inc_phase_pct = 100 * diameter_inc_phase_rel,
      biomass_inc_t0_g = shoot_est_g_inc_t0,
      biomass_inc_phase_pct = 100 * shoot_est_g_inc_phase_rel
    )

  # Only paired shoot and root measurements can contribute a root:shoot ratio.
  harvest <- read_observed("harvest_masses") |>
    filter(is.finite(root_biomass), is.finite(shoot_biomass)) |>
    mutate(root_shoot_biomass = root_biomass / shoot_biomass)

  senescence <- read_observed("tree_senescence")
  phenology <- read_observed("tree_phenology_transitions") |>
    filter(stage %in% 2:4) |>
    mutate(stage_label = factor(paste("Stage", stage)), leafout = doy)

  # Several responses share a source table. Keep the response name with its source.
  sources <- list(
    chl = read_observed("tree_chlorophyll"),
    qy = read_observed("tree_quantum_yield"),
    condition = read_observed("tree_condition"),
    remaining_green = senescence,
    chlavg = senescence,
    leafout = phenology
  )
  growth_names <- setdiff(names(growth), c("tree_id", "date"))
  for (response in growth_names) {
    sources[[response]] <- growth
  }
  for (response in c("shoot_biomass", "root_biomass", "root_shoot_biomass")) {
    sources[[response]] <- harvest
  }

  responses <- names(sources)
  result <- lapply(responses, function(response) {
    # Use the same column name for the response in every model.
    records <- sources[[response]] |>
      select(tree_id, any_of(c("date", "stage_label")), y_org = all_of(response)) |>
      filter(is.finite(y_org)) |>
      inner_join(metadata, by = "tree_id", relationship = "many-to-one")
    # Senesced beech leaves yielded 133 zeros on 12 November. Oak keeps November.
    if (response == "qy") {
      records <- filter(records, species != "fagus" | date <= as.Date("2025-10-20"))
    }
    # The common autumn chlorophyll model covers eight measurements through 21 October.
    # Later readings on the few remaining green leaves stay in the observations.
    if (response == "chlavg") {
      records <- filter(records, date <= as.Date("2025-10-21"))
    }
    records
  })
  setNames(result, responses)
}

# Set reference levels and response scale within species ----

prepare_response <- function(d, species_id, response, raw_fit) {
  d <- filter(d, species == species_id)
  # Explicit ordering makes the factor levels and reference treatments reproducible.
  # Sorting rows also makes the numerical optimizer's results reproducible.
  if (response == "biomass_inc_phase_pct") {
    d <- arrange(d, boxlabel, date, tree_id)
  } else if (response %in% c(
    "condition", "remaining_green", "chlavg",
    "shoot_biomass", "root_biomass", "root_shoot_biomass"
  )) {
    d <- arrange(d, tree_id, across(any_of("date")))
  } else {
    d <- arrange(d, as.character(tree_id), across(any_of(c("date", "stage_label"))))
  }

  d <- mutate(
    d,
    tree_id = factor(as.character(tree_id)),
    boxlabel = factor(boxlabel),
    block = factor(block),
    roof_group = factor(roof_group),
    robinia = factor(robinia, c("without-robinia", "with-robinia")),
    precipitation = factor(precipitation, c("control", "drought")),
    culture = factor(culture, c("mono", "mixed")),
    soil_origin = factor(soil_origin, c("inoc-robinia", "inoc-beech")),
    # Keep growth in its own units and standardise the other responses within species.
    y = if (raw_fit) y_org else as.numeric(scale(y_org))
  )
  if ("date" %in% names(d)) {
    # Treat dates as separate measurements without assuming a linear trend.
    d$date <- factor(d$date)
  }
  stopifnot(
    !anyNA(d),
    !anyDuplicated(d[intersect(c("tree_id", "date", "stage_label"), names(d))])
  )
  as.data.frame(d)
}

# Define the units of the original measurements ----

# Figure 4 reports standardised contrasts for every response. The growth models
# themselves use raw units; the other species-specific models use z scores.
units <- c(
  biomass_inc_t0_g = "g",
  biomass_inc_phase_pct = "percentage points",
  qy = "Fv/Fm",
  chl = "SPAD units",
  condition = "score points",
  remaining_green = "percentage points",
  leafout = "day-of-year difference",
  chlavg = "SPAD units",
  shoot_biomass = "g",
  root_biomass = "g",
  root_shoot_biomass = "g root / g shoot",
  height = "cm",
  height_inc_t0 = "cm",
  height_inc_phase_pct = "%",
  diameter = "mm",
  diameter_inc_t0 = "mm",
  diameter_inc_phase_pct = "%"
)

size_traits <- c(
  "height", "height_inc_t0", "height_inc_phase_pct",
  "diameter", "diameter_inc_t0", "diameter_inc_phase_pct"
)
growth_traits <- c("biomass_inc_t0_g", "biomass_inc_phase_pct", size_traits)
