# Give the 35 fitted models the names and order used in Table S1.

# Translate the response codes used in the analysis ----

species_names <- c(fagus = "Beech", quercus = "Oak")

response_names <- c(
  biomass_inc_t0_g = "Absolute estimated shoot increment",
  biomass_inc_phase_pct = "Phase-wise relative estimated shoot increment",
  shoot_biomass = "Measured shoot biomass",
  root_biomass = "Measured root biomass",
  root_shoot_biomass = "Root:shoot ratio",
  qy = "Quantum yield",
  chl = "Chlorophyll",
  condition = "Vitality (%)",
  leafout = "Leaf-out",
  remaining_green = "Senescence (%)",
  chlavg = "Senescence (Chl)"
)

height_diameter_names <- c(
  height = "Height",
  height_inc_t0 = "Height increment",
  height_inc_phase_pct = "Phase-wise relative height increment",
  diameter = "Basal diameter",
  diameter_inc_t0 = "Basal diameter increment",
  diameter_inc_phase_pct = "Phase-wise relative diameter increment"
)


# List the models fitted for the main and supplementary figures ----

# Oak had no autumn canopy or senescence-chlorophyll measurements.
plant_jobs <- expand.grid(
  species_id = names(species_names),
  response = names(response_names),
  stringsAsFactors = FALSE
) |>
  filter(!(species_id == "quercus" & response %in% c("remaining_green", "chlavg"))) |>
  transmute(
    model = paste(species_id, response, sep = "__"),
    species = unname(species_names[species_id]),
    response,
    response_label = unname(response_names[response]),
    category = "Plant treatment model"
  ) |>
  arrange(match(species, species_names), match(response, names(response_names)))

water_job <- tibble(
  model = "swc", species = "All containers", response = "swc",
  response_label = "Soil water content", category = "SWC treatment model"
)

root_mass_jobs <- tibble(
  model = paste0(names(species_names), "__root_mass_at_same_shoot"),
  species = unname(species_names),
  response = "size_adjusted_root_mass",
  response_label = "Root biomass at comparable measured shoot biomass (S8)",
  category = "Size-adjusted harvest model"
)

height_diameter_jobs <- expand.grid(
  species_id = names(species_names),
  response = names(height_diameter_names),
  stringsAsFactors = FALSE
) |>
  transmute(
    model = paste(species_id, response, sep = "__"),
    species = unname(species_names[species_id]),
    response,
    response_label = unname(height_diameter_names[response]),
    category = "Additional temporal growth model"
  )


# Put models into the groups used in the supplement ----

jobs <- bind_rows(water_job, plant_jobs, root_mass_jobs, height_diameter_jobs) |>
  mutate(
    model_group = case_when(
      response == "swc" ~ "Soil water content",
      response == "size_adjusted_root_mass" ~ "Size-adjusted root mass",
      category == "Additional temporal growth model" ~ "Temporal height and diameter",
      response %in% c("shoot_biomass", "root_biomass", "root_shoot_biomass", "leafout", "chlavg") ~
        "Overall effects on biomass at harvest, leaf-out and chlorophyll during senescence",
      TRUE ~ "Plant models with date-specific treatment effects"
    )
  )

jobs$file <- file.path(build, "models", paste0(jobs$model, ".rds"))
stopifnot(nrow(jobs) == 35L, !anyDuplicated(jobs$model))

# Show the missing models by name if the table is requested too early.
missing <- jobs$model[!file.exists(jobs$file)]
if (length(missing)) {
  stop("Run the model steps in run_all.R before making Table S1. Missing fits: ",
       paste(missing, collapse = ", "))
}
