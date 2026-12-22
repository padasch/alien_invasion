# Compare roots at equal shoot mass in each species.
# Inputs: Cleaned harvest, container and tree records.
# Run from the project root in a fresh R session or use run_all.R.

source("scripts/setup.R", local = TRUE)

# Match harvested shoot and root masses to treatments ----

source("scripts/functions/observations.R", local = TRUE)
suppressPackageStartupMessages(library(lme4))

masses <- read_observed("harvest_masses")
design <- metadata |>
  semi_join(masses, by = "tree_id") |>
  select(tree_id, species, robinia, precipitation, culture,
    soil_origin = soiltype,
    block, roof_group, boxlabel
  ) |>
  arrange(tree_id)
stopifnot(setequal(design$tree_id, masses$tree_id))

harvest <- left_join(design, masses, by = "tree_id", relationship = "one-to-one") |>
  relocate(root_biomass, shoot_biomass, .after = species) |>
  mutate(
    robinia = factor(robinia, names(STUDY_ROBINIA_LABELS)),
    precipitation = factor(precipitation, names(STUDY_PRECIP_COLOURS)),
    culture = factor(culture, names(STUDY_STAND_LINES)),
    soil_origin = factor(soil_origin, c("inoc-robinia", "inoc-beech")),
    across(c(block, roof_group, boxlabel), factor)
  )

stopifnot(
  nrow(harvest) == 255L,
  !anyDuplicated(harvest$tree_id),
  !anyNA(harvest),
  all(is.finite(harvest$root_biomass) & harvest$root_biomass > 0),
  all(is.finite(harvest$shoot_biomass) & harvest$shoot_biomass > 0)
)

# Compare root mass at the same shoot mass ----

formula <- log(root_biomass) ~ log_shoot_centered + robinia + precipitation +
  culture + soil_origin + block + (1 | roof_group) + (1 | boxlabel)

fit_species <- function(data) {
  species <- unique(data$species)

  # One reference shoot mass for the numerical example, averaging the 16
  # soil-origin × treatment cell means with equal weight.
  cell_means <- summarise(
    data,
    shoot_g = mean(shoot_biomass),
    .by = c(robinia, precipitation, culture, soil_origin)
  )
  stopifnot(nrow(cell_means) == 16L)

  # Centre the shoot-mass axis on the mean of the 16 cell means.
  example_shoot <- mean(cell_means$shoot_g)
  data <- droplevels(data) |>
    mutate(log_shoot_centered = log(shoot_biomass) - log(example_shoot))

  model_file <- file.path(build, "models", paste0(species, "__root_mass_at_same_shoot.rds"))
  fit <- lmer(
    formula,
    data = data,
    REML = TRUE,
    control = lmerControl(
      optimizer = "bobyqa",
      check.rankX = "stop.deficient",
      check.conv.singular = "ignore"
    )
  )
  stopifnot(
    nobs(fit) == nrow(data),
    fit@optinfo$conv$opt == 0L,
    !length(fit@optinfo$conv$lme4$messages)
  )

  # Read the fitted coefficients shared by all trees.
  beta <- fixef(fit)
  V <- vcov(fit)
  # Adjust the uncertainty for the number of independent experimental units.
  V_kr <- pbkrtest::vcovAdj(fit)

  # Give each combination of treatments and blocks equal weight at the reference shoot mass.
  factors <- c("robinia", "precipitation", "culture", "soil_origin", "block")
  grid <- expand.grid(lapply(data[factors], levels), KEEP.OUT.ATTRS = FALSE)
  for (factor_name in factors) {
    grid[[factor_name]] <- factor(grid[[factor_name]], levels(data[[factor_name]]))
  }
  # Zero here means the reference shoot mass after centring.
  grid$log_shoot_centered <- 0
  X <- model.matrix(
    delete.response(terms(fit)),
    grid,
    contrasts.arg = attr(getME(fit, "X"), "contrasts")
  )

  stopifnot(
    identical(colnames(X), names(beta)),
    max(abs(drop(X %*% beta) - predict(fit, grid, re.form = NA))) < 1e-9
  )

  groups <- levels(data$robinia)
  # Average the other factors separately with and without live Robinia.
  examples <- t(vapply(
    groups,
    function(group) colMeans(X[grid$robinia == group, ]),
    setNames(numeric(length(beta)), names(beta))
  ))

  # With minus without Robinia on the log scale.
  ratio_weights <- examples[2L, ] - examples[1L, ]

  # Each point on the curves has its own Kenward–Roger interval.
  log_interval <- function(weights) {
    estimate <- drop(weights %*% beta)
    se <- sqrt(sum((weights %*% V_kr) * weights))

    df <- pbkrtest::Lb_ddf(matrix(weights, nrow = 1L), V, V_kr)
    # Use the degrees of freedom for this particular fitted value.
    width <- qt(.975, df) * se
    c(estimate = estimate, lower = estimate - width, upper = estimate + width, df = df)
  }

  # Exponentiating the log difference gives the ratio of the two root masses.
  ratio_interval <- log_interval(ratio_weights)
  stopifnot(abs(unname(ratio_interval["estimate"]) - beta[["robiniawith-robinia"]]) < 1e-9)
  ratios <- exp(ratio_interval[c("estimate", "lower", "upper")])

  # Draw both curves only where their observed shoot-mass ranges overlap.
  group_ranges <- summarise(
    data,
    minimum = min(shoot_biomass),
    maximum = max(shoot_biomass),
    .by = robinia
  )
  # Start at the higher minimum and end at the lower maximum.
  support <- c(max(group_ranges$minimum), min(group_ranges$maximum))
  stopifnot(support[2L] > support[1L], between(example_shoot, support[1L], support[2L]))
  # Choose evenly spaced points for the two lines.
  shoot <- seq(support[1L], support[2L], length.out = 201L)

  curves <- bind_rows(lapply(
    groups,
    function(group) {
      weights <- examples[rep(group, length(shoot)), , drop = FALSE]
      # Change only shoot mass as we move along each line.
      weights[, "log_shoot_centered"] <- log(shoot) - log(example_shoot)
      intervals <- t(apply(weights, 1L, log_interval))
      tibble(
        species,
        robinia = group,
        shoot_g = shoot,
        root_g = exp(intervals[, "estimate"]),
        lower_g = exp(intervals[, "lower"]),
        upper_g = exp(intervals[, "upper"]),
        kr_df = intervals[, "df"]
      )
    }
  ))

  observations <- data |>
    mutate(in_plot = between(shoot_biomass, support[1L], support[2L]))

  effects <- tibble(
    species,
    n_trees = nrow(data),
    example_shoot_g = example_shoot,
    root_without_robinia_g = exp(sum(examples[1L, ] * beta)),
    root_with_robinia_g = exp(sum(examples[2L, ] * beta)),
    ratio = unname(ratios["estimate"]),
    percent = 100 * unname(ratios["estimate"] - 1),
    percent_lower = 100 * unname(ratios["lower"] - 1),
    percent_upper = 100 * unname(ratios["upper"] - 1),
    kr_df = unname(ratio_interval["df"])
  )

  diagnostics <- tibble(
    species,
    trees_fit = nrow(data),
    trees_shown = sum(observations$in_plot),
    blocks = n_distinct(data$block),
    roofs = n_distinct(data$roof_group),
    containers = n_distinct(data$boxlabel),
    shoot_min_shown_g = support[1L],
    shoot_max_shown_g = support[2L],
    rank = qr(getME(fit, "X"))$rank,
    fixed_coefficients = length(beta),
    converged = TRUE,
    singular = isSingular(fit),
    roof_variance = unname(VarCorr(fit)$roof_group[1L, 1L]),
    container_variance = unname(VarCorr(fit)$boxlabel[1L, 1L])
  )
  stopifnot(
    diagnostics$rank == diagnostics$fixed_coefficients,
    all(is.finite(curves$root_g) & curves$lower_g < curves$root_g & curves$root_g < curves$upper_g)
  )

  saveRDS(
    list(
      fit = fit,
      data = data,
      kr_covariance = V_kr,
      example_weights = examples,
      ratio_weights = ratio_weights
    ),
    model_file
  )

  list(
    observations = observations,
    curves = curves,
    effects = effects,
    diagnostics = diagnostics
  )
}

# Fit beech and oak separately ----

fits <- lapply(
  names(STUDY_SPECIES_LABELS),
  function(species_id) {
    fit_species(filter(harvest, species == species_id))
  }
)

observations <- bind_rows(lapply(fits, "[[", "observations"))
curves <- bind_rows(lapply(fits, "[[", "curves"))
effects <- bind_rows(lapply(fits, "[[", "effects"))
diagnostics <- bind_rows(lapply(fits, "[[", "diagnostics"))

stopifnot(identical(diagnostics$trees_fit, c(128L, 127L)))

write_csv(observations, file.path(data_dir, "harvest_observations.csv"))
write_csv(curves, file.path(data_dir, "fitted_curves.csv"))
write_csv(effects, file.path(data_dir, "robinia_effects.csv"))
write_csv(diagnostics, file.path(data_dir, "model_diagnostics.csv"))
