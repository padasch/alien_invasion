# Note S1. Compare soil effects with the other treatments.
# Inputs: Fitted plant models and results from scripts/models/03_plants.R.
# Run from the project root in a fresh R session or use run_all.R.

source("scripts/setup.R", local = TRUE)

library(lme4)
soil_data <- file.path(build, "si/note_s1")

# Take one direct effect per species and response for each treatment.
plant <- read_table_file(tables, "plant_overall", "Fit the plant models first.")
soil <- read_table_file(tables, "soil_plant_effects", "Fit the plant models first.") |>
  filter(is.na(date))

# Measure effect size irrespective of direction or significance.
direct <- bind_rows(
  plant |> filter(kind == "average") |>
    transmute(species, response, term, estimate = standardised_estimate),
  soil |> filter(term == "soil_origin") |> select(species, response, term, estimate)
)
magnitude <- direct |>
  summarise(responses = n(), median_abs_sd = median(abs(estimate)), .by = term)
stopifnot(nrow(magnitude) == 4L, all(magnitude$responses == 20L))
write_csv(magnitude, file.path(soil_data, "median_effects.csv"))

# The reported soil differences use beech-origin minus Robinia-origin soil.
write_csv(filter(soil, term == "soil_origin"), file.path(soil_data, "direct_soil_effects.csv"))

# Worked comparisons for the soil report. All predictions exclude random intercepts.
soil_levels <- c("inoc-robinia", "inoc-beech")
grid_variables <- c("soil_origin", "robinia", "precipitation", "culture", "date", "block")

# Compare beech quantum yield between soils ----

# The QY comparisons average equally across stand types, dates and blocks.
qy_file <- file.path(model_dir, "fagus__qy.rds")
if (!file.exists(qy_file)) stop("Fit the beech quantum yield model with scripts/models/03_plants.R.")
qy <- readRDS(qy_file)
qy_scale <- qy$diagnostics$raw_scale[[1L]]

# Recover the shift applied when quantum yield was standardised.
qy_offset <- mean(qy$data$y_org - qy_scale * qy$data$y)
stopifnot(max(abs(qy$data$y_org - qy_offset - qy_scale * qy$data$y)) < 1e-10)

# Predict at both soils for every combination of treatments, dates and blocks.
qy_grid <- expand.grid(lapply(qy$data[grid_variables], levels), KEEP.OUT.ATTRS = FALSE)
qy_design <- model.matrix(
  delete.response(terms(qy$fit)),
  qy_grid,
  contrasts.arg = attr(getME(qy$fit, "X"), "contrasts")
)
qy_beta <- fixef(qy$fit)
stopifnot(
  identical(colnames(qy_design), names(qy_beta)),
  identical(levels(qy_grid$soil_origin), soil_levels),
  max(abs(drop(qy_design %*% qy_beta) - predict(qy$fit, qy_grid, re.form = NA))) < 1e-10
)

# Within each Robinia-by-precipitation group, subtract the wetter-soil fit
# from the drier-soil fit. Express the difference and its interval in Fv/Fm.
qy_groups <- distinct(qy_grid, robinia, precipitation) |> arrange(robinia, precipitation)
qy_results <- lapply(seq_len(nrow(qy_groups)), function(i) {
  keep <- qy_grid$robinia == qy_groups$robinia[i] &
    qy_grid$precipitation == qy_groups$precipitation[i]
  # Average the predictions for Robinia-origin soil.
  wetter <- colMeans(qy_design[keep & qy_grid$soil_origin == soil_levels[1L], , drop = FALSE])
  # Use identical combinations for the beech-origin soil.
  drier <- colMeans(qy_design[keep & qy_grid$soil_origin == soil_levels[2L], , drop = FALSE])
  # A negative difference indicates lower quantum yield in the drier soil.
  L <- matrix(drier - wetter, nrow = 1L)
  df <- pbkrtest::Lb_ddf(L, vcov(qy$fit), qy$kr_covariance)
  point <- drop(L %*% qy_beta) * qy_scale
  half_width <- qt(.975, df) * sqrt(drop(L %*% qy$kr_covariance %*% t(L))) * qy_scale
  tibble(
    wetter_fit = qy_offset + sum(wetter * qy_beta) * qy_scale,
    drier_fit = qy_offset + sum(drier * qy_beta) * qy_scale,
    difference = point,
    lower = point - half_width,
    upper = point + half_width
  )
})

qy_contrasts <- bind_cols(qy_groups, bind_rows(qy_results))
stopifnot(
  nrow(qy_contrasts) == 4L,
  max(abs(qy_contrasts$drier_fit - qy_contrasts$wetter_fit - qy_contrasts$difference)) < 1e-10,
  all(qy_contrasts$upper[qy_contrasts$robinia == "with-robinia"] < 0),
  all(qy_contrasts$lower[qy_contrasts$robinia == "without-robinia"] < 0),
  all(qy_contrasts$upper[qy_contrasts$robinia == "without-robinia"] > 0)
)

write_csv(qy_contrasts, file.path(soil_data, "beech_qy_conditional_soil.csv"))
