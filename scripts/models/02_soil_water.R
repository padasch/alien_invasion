# Model soil water content for 72 containers on 19 dates.
# Inputs: Cleaned container assignments and soil water measurements.
# Run from the project root in a fresh R session or use run_all.R.

source("scripts/setup.R", local = TRUE)

data_dir <- file.path(build, "data/water")
soil_data <- file.path(build, "si/note_s1")
droughts <- transmute(STUDY_DROUGHTS, event = label, start, end, middle = mid)

# Four containers share each roof. For example, b1-p1-c2 belongs to roof b1-p1 in block b1.
containers <- read_clean("meta_box") |>
  mutate(
    # Removing the final container code leaves the roof identifier.
    roof_group = sub("-c[0-9]+$", "", boxlabel),
    # The first part of the container name identifies its block.
    block = sub("-.*$", "", boxlabel)
  )
water <- read_clean("box_soilwater")

# Set up the model data and the two drought windows ----

# Include measured zeros. The first level of each factor is its reference.
d <- water |>
  filter(between(date, as.Date("2025-03-01"), as.Date("2025-11-30"))) |>
  inner_join(containers, by = "boxlabel", relationship = "many-to-one") |>
  transmute(
    boxlabel = factor(boxlabel),
    measurement_date = date,
    date = factor(date),
    y = swc,
    robinia = factor(robinia, c("without-robinia", "with-robinia")),
    precipitation = factor(precipitation, c("control", "drought")),
    culture = factor(culture, c("mono", "mixed")),
    soil_origin = factor(soiltype, c("inoc-robinia", "inoc-beech")),
    block = factor(block),
    roof_group = factor(roof_group)
  )

stopifnot(
  !anyNA(d),
  nrow(d) == 1368L,
  nlevels(d$date) == 19L,
  nlevels(d$roof_group) == 18L,
  nlevels(d$boxlabel) == 72L
)

dates <- sort(unique(d$measurement_date))

drought_period <- function(date) {
  case_when(
    between(date, droughts$start[1], droughts$end[1]) ~ "D1",
    between(date, droughts$start[2], droughts$end[2]) ~ "D2",
    TRUE ~ "Non-drought"
  )
}

# Compare measured SWC between soils ----

daily <- d |>
  summarise(mean_swc = mean(y), n = n(), .by = c(date, soil_origin)) |>
  pivot_wider(names_from = soil_origin, values_from = c(mean_swc, n)) |>
  mutate(beech_minus_robinia_pp = `mean_swc_inoc-beech` - `mean_swc_inoc-robinia`)

# Count a container once even if it recorded 0% SWC on several drought dates.
zeros <- d |>
  filter(drought_period(measurement_date) != "Non-drought") |>
  summarise(any_zero = any(y == 0), .by = c(boxlabel, soil_origin, robinia)) |>
  summarise(
    containers = n(),
    recorded_zero = sum(any_zero),
    .by = c(soil_origin, robinia)
  ) |>
  arrange(robinia, soil_origin)

write_csv(daily, file.path(soil_data, "swc_daily_observed.csv"))
write_csv(zeros, file.path(soil_data, "swc_drought_recorded_zeros.csv"))

# Summarise drought SWC with and without Robinia for Results 3.1 ----

# First average the three measurements for each container. The SD below then
# measures the spread between the 36 containers in each Robinia group.
container_drought <- d |>
  filter(drought_period(measurement_date) != "Non-drought") |>
  summarise(
    mean_swc = mean(y),
    measurements = n(),
    zero_observed = any(y == 0),
    .by = c(robinia, boxlabel)
  )

observed_drought <- container_drought |>
  summarise(
    n_containers = n(),
    mean_swc_pct = mean(mean_swc),
    sd_swc_pct = sd(mean_swc),
    any_zero_containers = sum(zero_observed),
    .by = robinia
  )

stopifnot(
  all(container_drought$measurements == 3L),
  all(observed_drought$n_containers == 36L)
)

write_csv(observed_drought, file.path(data_dir, "drought_swc_by_robinia.csv"))

# Model soil water content and compare treatment effects during and outside drought.

# Fit the SWC model ----

# Each measurement date has its own treatment effects and interactions. Each
# container has repeated SWC measurements and shares its roof with three others.
variables <- c("robinia", "precipitation", "culture", "soil_origin")
fixed <- y ~ date * (robinia * precipitation * culture * soil_origin) + block
coding <- lapply(d[c("date", variables, "block")], function(x) contr.treatment(levels(x)))

fit <- nlme::lme(
  fixed,
  data = d,
  random = ~1 | roof_group / boxlabel,
  method = "REML",
  contrasts = coding,
  na.action = na.fail,
  control = nlme::lmeControl(
    opt = "optim",
    maxIter = 100,
    msMaxIter = 200,
    niterEM = 40
  )
)

saveRDS(list(fit = fit, data = d), file.path(build, "models", "swc.rds"))

# Predict SWC for every combination of date, treatment and block ----

# Each combination appears once, so the treatment comparisons can give each
# block and each level of the other treatments equal weight.
prediction_factors <- lapply(d[c("date", variables, "block")], function(x) {
  factor(levels(x), levels(x))
})
grid <- expand_grid(!!!prediction_factors)

beta <- nlme::fixef(fit)
covariance <- vcov(fit)[names(beta), names(beta)]

# Translate each treatment combination into a row of coefficient multipliers.
design <- model.matrix(
  delete.response(terms(fixed)), grid,
  contrasts.arg = fit$contrasts
)[, names(beta), drop = FALSE]

stopifnot(
  length(beta) == 306L,
  is.null(fit$modelStruct$corStruct),
  max(abs(drop(design %*% beta) - predict(fit, grid, level = 0))) < 1e-8
)

# Calculate an estimate and pointwise 95% interval for each comparison ----

# Each row of weights defines a comparison of fitted SWC values. The variance
# uses the full coefficient covariance, including terms shared by the groups.
interval <- function(weights) {
  estimate <- drop(weights %*% beta)
  se <- sqrt(pmax(0, rowSums((weights %*% covariance) * weights)))

  # Use the smallest denominator df among the coefficients in this comparison.
  df <- apply(abs(weights) > 1e-10, 1, function(active) {
    min(fit$fixDF$X[names(beta)[active]])
  })
  width <- qt(.975, df) * se

  tibble(
    estimate, se, df,
    lower = estimate - width,
    upper = estimate + width,
    significant = lower > 0 | upper < 0
  )
}

# Calculate the four direct effects and their interactions on each date ----

# For example, RP is the difference between the Robinia effects under the two
# precipitation treatments, averaged over stands, soils and blocks.
factor_codes <- c(R = "robinia", P = "precipitation", C = "culture", S = "soil_origin")
term_codes <- c(
  "R", "P", "C", "S",
  "RP", "RC", "PC", "RS", "PS", "CS",
  "RPC", "RPS", "RCS", "PCS",
  "RPCS"
)

date_keys <- expand_grid(date = dates, term = term_codes)
dated_weights <- matrix(
  0, nrow = nrow(date_keys), ncol = length(beta),
  dimnames = list(NULL, names(beta))
)

for (i in seq_len(nrow(date_keys))) {
  # Split combinations such as RP into the two factors being compared.
  term <- strsplit(date_keys$term[i], "", fixed = TRUE)[[1]]
  included <- factor_codes[term]
  # Use only predictions for this date.
  same_date <- as.character(grid$date) == as.character(date_keys$date[i])
  # Give each of the three blocks one third of the weight.
  weights <- as.numeric(same_date) / nlevels(grid$block)

  for (variable in variables) {
    if (variable %in% included) {
      # A treatment difference is the second level minus the first. For an
      # interaction, multiplying the signs produces a difference of differences.
      sign <- 2 * (as.integer(grid[[variable]]) - 1) - 1
      weights <- weights * sign
    } else {
      # Average equally over factors outside the comparison.
      weights <- weights / nlevels(grid[[variable]])
    }
  }

  # Collect the contribution from each coefficient across the selected rows.
  dated_weights[i, ] <- colSums(design * weights)
}

# Average the comparisons over all dates, non-drought dates and drought dates ----

period_names <- c("All measurement dates", "Non-drought dates", "Drought dates")
period_keys <- expand_grid(period = period_names, term = term_codes)
is_drought <- drought_period(date_keys$date) != "Non-drought"

period_weights <- matrix(
  0, nrow = nrow(period_keys), ncol = length(beta),
  dimnames = list(NULL, names(beta))
)

for (i in seq_len(nrow(period_keys))) {
  # Choose the dates contributing to this period.
  in_period <- switch(
    period_keys$period[i],
    "All measurement dates" = rep(TRUE, nrow(date_keys)),
    "Non-drought dates" = !is_drought,
    "Drought dates" = is_drought
  )

  # Within these dates, keep only the requested treatment comparison.
  selected_dates <- in_period & date_keys$term == period_keys$term[i]
  # Give each included date the same weight.
  period_weights[i, ] <- colMeans(dated_weights[selected_dates, , drop = FALSE])
}

periods <- bind_cols(period_keys, interval(period_weights))
write_csv(periods, file.path(data_dir, "swc_effects_by_period.csv"))

# One direct effect per date gives the number of distinct SWC measurements.
drought_dates <- is_drought[date_keys$term == "R"]

period_effects <- periods |>
  filter(term %in% names(factor_codes), period != period_names[1]) |>
  mutate(
    treatment = unname(factor_codes[term]),
    measured_dates = if_else(period == "Non-drought dates", sum(!drought_dates), sum(drought_dates)),
    period = recode(
      period,
      "Non-drought dates" = "Other measured dates",
      "Drought dates" = "Drought dates (D1/D2)"
    )
  )

# Save all plotting inputs so redrawing Fig. 2 never triggers model fitting.
write_csv(period_effects, file.path(data_dir, "period_effects.csv"))

# Build the fitted SWC time series for Fig. 2 ----

# Each curve averages the predictions over both soils and all three blocks.
groups <- split(
  seq_len(nrow(grid)),
  interaction(grid$date, grid$robinia, grid$precipitation, grid$culture)
)
curve_keys <- bind_rows(lapply(groups, function(i) {
  grid[i[1], c("date", "robinia", "precipitation", "culture")]
}))
curve_weights <- do.call(rbind, lapply(groups, function(i) {
  colMeans(design[i, , drop = FALSE])
}))

swc <- bind_cols(curve_keys, interval(curve_weights)) |>
  mutate(measurement_date = as.Date(as.character(date)))

write_csv(swc, file.path(data_dir, "swc_trajectories.csv"))

# Compare drought and non-drought reductions in SWC ----

# Subtract the two sets of weights before calculating the interval. This keeps
# the shared uncertainty of the estimates from the same model.
direct_codes <- c("R", "P", "C")
drought_rows <- match(direct_codes, ifelse(period_keys$period == "Drought dates", period_keys$term, NA))
other_rows <- match(direct_codes, ifelse(period_keys$period == "Non-drought dates", period_keys$term, NA))

change_weights <- period_weights[drought_rows, , drop = FALSE] -
  period_weights[other_rows, , drop = FALSE]

# Figure 2d shows reductions (reference minus treatment), so reverse the sign
# of the estimate and switch the lower and upper limits.
period_changes <- bind_cols(
  tibble(treatment = unname(factor_codes[direct_codes])),
  interval(change_weights)
) |>
  mutate(
    reduction_change = -estimate,
    reduction_lower = -upper,
    reduction_upper = -lower
  )

expected_change <- periods$estimate[drought_rows] - periods$estimate[other_rows]
stopifnot(max(abs(period_changes$estimate - expected_change)) < 1e-9)

write_csv(period_changes, file.path(data_dir, "drought_minus_non_drought_effects.csv"))
