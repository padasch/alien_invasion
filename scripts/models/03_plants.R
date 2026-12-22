# Fit 32 plant models and calculate overall and date-specific effects.
# Inputs: Run scripts/01_prepare.R first.
# Run from the project root in a fresh R session or use run_all.R.

source("scripts/setup.R", local = TRUE)

library(lme4)
# Fix the reference levels before building model matrices.
options(contrasts = c("contr.treatment", "contr.poly"))
source("scripts/functions/model_inputs.R", local = TRUE)
source("scripts/functions/factorial_effects.R", local = TRUE)

# Specify the models for repeated and one-time measurements ----

# For repeated growth and physiological measurements, estimate the treatment
# effects separately at each date. Random intercepts group trees from the same
# container and roof, and link repeated measurements on each tree.
temporal_formula <- y ~ date * (robinia * precipitation * culture * soil_origin) +
  block + (1 | roof_group) + (1 | boxlabel) + (1 | tree_id)

# Leaf-out, autumn chlorophyll and harvest models estimate a common treatment
# effect. Listing main terms first fixes their order in the coefficient table.
common_formula <- function(response) {
  # For leaf-out we compare treatments across the observed spring stages.
  if (response == "leafout") {
    return(y ~ stage_label + robinia + precipitation + culture + block +
      (1 | roof_group) + (1 | boxlabel) + (1 | tree_id) + soil_origin +
      robinia * precipitation * culture * soil_origin)
  }

  # Two treatment combinations have no green-leaf chlorophyll readings.
  # Keep interactions among the three plant treatments and two-way soil terms.
  if (response == "chlavg") {
    return(y ~ date + robinia + precipitation + culture + block +
      (1 | roof_group) + (1 | boxlabel) + (1 | tree_id) + soil_origin +
      robinia * precipitation * culture + soil_origin:(robinia + precipitation + culture))
  }

  # Each harvested tree contributes one shoot, root or root:shoot measurement.
  y ~ precipitation + robinia + culture + block + (1 | roof_group) + (1 | boxlabel) +
    soil_origin + precipitation * robinia * culture * soil_origin
}

# Choose a model for each species and response ----

observations <- model_inputs()

# Set up one fit per native species and response.
jobs <- expand_grid(species_id = c("fagus", "quercus"), response = names(units)) |>
  filter(!(species_id == "quercus" & response %in% c("remaining_green", "chlavg"))) |>
  mutate(mode = case_when(
    response %in% size_traits ~ "size",
    response %in% c("leafout", "chlavg", "shoot_biomass", "root_biomass", "root_shoot_biomass") ~ "common",
    TRUE ~ "temporal"
  ))
stopifnot(nrow(jobs) == 32L)

# Stop if any fixed effect cannot be estimated. Record singular fits separately.
control <- lmerControl(
  optimizer = "bobyqa",
  optCtrl = list(maxfun = 200000L),
  check.rankX = "stop.deficient",
  check.conv.singular = "ignore"
)

# Fit one model and save its treatment effects ----

fit_one <- function(i) {
  response <- jobs$response[i]
  species_id <- jobs$species_id[i]
  mode <- jobs$mode[i]
  raw_fit <- response %in% growth_traits

  # Select the species and place this response on the model scale.
  d <- prepare_response(observations[[response]], species_id, response, raw_fit)
  # Use a separate treatment effect at each date for growth and physiology.
  f <- if (mode == "common") common_formula(response) else temporal_formula
  model_id <- paste(species_id, response, sep = "__")
  message("Fitting ", model_id, " (", nrow(d), " observations)")

  # Fit by restricted maximum likelihood and stop on missing observations.
  fit <- lmer(f, data = d, REML = TRUE, control = control, na.action = na.fail)
  # Check that all coefficients are estimable and the fitting algorithm converged.
  X <- getME(fit, "X")
  stopifnot(
    nobs(fit) == nrow(d),
    ncol(X) == qr(X)$rank,
    fit@optinfo$conv$opt == 0L,
    !length(fit@optinfo$conv$lme4$messages)
  )

  # Growth models fit grams, centimetres or millimetres (or percent change).
  # Other responses were standardised before fitting.
  response_sd <- sd(d$y_org)
  # One unit on the standardised scale equals one observed SD.
  raw_scale <- if (raw_fit) 1 else response_sd
  contrasts <- model_contrasts(fit, d, response, species_id, mode, raw_scale, response_sd)
  diagnostics <- tibble(
    observations = nrow(d),
    fixed_rank = ncol(X),
    singular = isSingular(fit),
    raw_scale,
    response_sd
  )

  # Keep data, intervals and the fitted model together so each figure can
  # be traced back to the observations and coefficients.
  bundle <- c(list(fit = fit, data = d, diagnostics = diagnostics), contrasts)
  out <- file.path(model_dir, paste0(model_id, ".rds"))
  # Write to a temporary file first so an interrupted save cannot replace a good fit.
  temp <- tempfile(pattern = model_id, tmpdir = model_dir)
  saveRDS(bundle, temp)
  stopifnot(file.rename(temp, out))
  message("Completed ", model_id)
  contrasts$results
}

# Run the species-by-response fits ----

# Fit one model at a time. This keeps the console in study order, avoids
# sharing a graphics or matrix session and stops at the first fitting error.
results <- lapply(seq_len(nrow(jobs)), fit_one)

# Export the overall, date-specific and soil effects ----

effects <- bind_rows(results)

# Set the extra height and diameter models aside for Figure S6.
main <- filter(effects, !response %in% size_traits)

# An empty date identifies an effect averaged across dates.
overall <- filter(main, is.na(date), kind != "soil") |> select(-date)

# A dated row describes the effect at that measurement.
temporal <- filter(main, !is.na(date), kind != "soil") |>
  mutate(phase = case_when(
    date <= as.Date("2025-06-20") ~ "Spring",
    date <= as.Date("2025-09-01") ~ "Summer", TRUE ~ "Autumn"
  ))

# Put soil comparisons in their own table for Note S1.
soil <- filter(main, kind == "soil") |>
  transmute(
    species,
    response,
    date,
    term,
    estimate = standardised_estimate,
    lower = kr_lower_sd,
    upper = kr_upper_sd,
    units = "SD",
    significant = kr_excludes_zero,
    raw_estimate,
    raw_lower,
    raw_upper,
    raw_units,
    df = kr_df
  )
size <- filter(effects, response %in% size_traits)
stopifnot(
  nrow(overall) == 140L,
  nrow(temporal) == 784L,
  nrow(soil) == 1052L,
  nrow(size) == 84L,
  !anyDuplicated(effects[c("species", "response", "date", "term")])
)

write_csv(overall, file.path(tables, "plant_overall.csv"))
write_csv(temporal, file.path(tables, "plant_temporal.csv"))
write_csv(soil, file.path(tables, "soil_plant_effects.csv"))
write_csv(size, file.path(tables, "size_overall.csv"))
