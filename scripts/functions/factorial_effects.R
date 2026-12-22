# Define the comparisons across the 16 treatment combinations ----

# Give the reference level of each factor a minus sign and the treatment
# level a plus sign. For soil origin, the reference is the wetter Robinia soil.
cells <- expand_grid(
  robinia = 0:1,
  precipitation = 0:1,
  culture = 0:1,
  soil_origin = 0:1
)

# Convert 0 and 1 to subtraction and addition signs for each comparison.
r <- 2 * cells$robinia - 1
p <- 2 * cells$precipitation - 1
m <- 2 * cells$culture - 1
s <- 2 * cells$soil_origin - 1
treatment_terms <- c("robinia", "precipitation", "culture")

# For the direct Robinia effect, subtract without-Robinia from with-Robinia
# in each of the eight precipitation × stand × soil combinations and average.
# A two-way interaction averages four differences of those differences.
# Three-way interactions average over the two levels of the remaining factor.
weights <- rbind(
  # Each direct effect averages eight comparisons with the other factors held fixed.
  robinia = r / 8,
  precipitation = p / 8,
  culture = m / 8,
  # Each pair leaves two other factors with four possible combinations.
  robinia_precipitation = r * p / 4,
  robinia_culture = r * m / 4,
  precipitation_culture = p * m / 4,
  # For the three plant treatments, average across the two soils.
  robinia_precipitation_culture = r * p * m / 2,
  # Repeat these comparisons for the soil analysis in Note S1.
  soil_origin = s / 8,
  soil_origin_robinia = s * r / 4,
  soil_origin_precipitation = s * p / 4,
  soil_origin_culture = s * m / 4,
  soil_origin_robinia_precipitation = s * r * p / 2,
  soil_origin_robinia_culture = s * r * m / 2,
  soil_origin_precipitation_culture = s * p * m / 2,
  # With all four factors in the interaction, no factor remains to average over.
  soil_origin_robinia_precipitation_culture = s * r * p * m
)
stopifnot(all(abs(rowSums(weights)) < 1e-12))

# Calculate the numbers printed on the heatmap ----

# Display rounding follows the manuscript: round the two component effects
# before subtracting for the labelled plant interactions. CI and tests always
# use the unrounded fitted contrasts.
display_effects <- function(values, estimate) {
  # Compare treatments only within otherwise identical combinations.
  simple <- function(treatment) {
    # Mark the rows where the treatment is present.
    treated <- cells[[treatment]] == 1L
    other_factors <- setdiff(names(cells), treatment)
    # Check that each treated row has the right reference case in the same position.
    treated_groups <- as.data.frame(cells[treated, other_factors])
    reference_groups <- as.data.frame(cells[!treated, other_factors])
    stopifnot(identical(treated_groups, reference_groups))

    mutate(cells[treated, ], effect = values[treated] - values[!treated])
  }

  # Round the two conditional effects in hundredths of an SD before subtraction.
  pair <- function(simple_effect, moderator) {
    # Average all combinations at the reference level of the second factor.
    reference_effect <- mean(simple_effect$effect[simple_effect[[moderator]] == 0])
    # Repeat at the other level so the difference measures the interaction.
    treatment_effect <- mean(simple_effect$effect[simple_effect[[moderator]] == 1])
    (round(100 * treatment_effect) - round(100 * reference_effect)) / 100
  }

  # Average over soil first; these four precipitation effects give the three-way comparison.
  precipitation <- simple("precipitation")
  precipitation <- summarise(precipitation, effect = mean(effect), .by = c(robinia, culture))
  robinia_sign <- 2 * precipitation$robinia - 1
  stand_sign <- 2 * precipitation$culture - 1
  rounded_effect <- round(100 * precipitation$effect)
  triple <- sum(robinia_sign * stand_sign * rounded_effect) / 100

  c(
    round(estimate[1:3], 2),
    pair(simple("robinia"), "precipitation"),
    pair(simple("culture"), "robinia"),
    pair(precipitation, "culture"),
    triple
  )
}

# Estimate treatment effects and their confidence intervals ----

# Build a fixed-effect design row for each treatment combination and date.
# All rows use the same block: its additive coefficient cancels in differences.
model_contrasts <- function(fit, d, response, species_id, mode, raw_scale, response_sd) {
  # The leaf-out model uses stages, while the growth models use dates.
  time_column <- intersect(c("date", "stage_label"), names(d))
  times <- if (length(time_column)) levels(d[[time_column]]) else "harvest"
  # Make one row for each date and treatment combination.
  grid <- cross_join(tibble(time = times), cells)
  # Use an observed row as a template for its factor levels and block.
  predicted <- d[rep(1L, nrow(grid)), , drop = FALSE]
  for (factor_name in names(cells)) {
    # Look up the two labels, in reference-then-treatment order.
    lv <- levels(d[[factor_name]])
    # R counts from 1, so add 1 to the zero-based treatment codes.
    predicted[[factor_name]] <- factor(lv[grid[[factor_name]] + 1L], lv)
  }
  if (length(time_column)) {
    predicted[[time_column]] <- factor(grid$time, times)
  }

  # Read the fitted coefficients shared by all trees.
  beta <- fixef(fit)
  # Translate each treatment combination into a row of coefficient multipliers.
  design <- model.matrix(
    delete.response(terms(fit)),
    predicted,
    contrasts.arg = attr(getME(fit, "X"), "contrasts")
  )
  stopifnot(identical(colnames(design), names(beta)))
  # One column per date (or stage), one row per treatment combination.
  predictions <- predict(fit, predicted, re.form = NA)
  means_by_date <- matrix(predictions, nrow = nrow(cells))
  # Average across dates separately for each treatment combination.
  cell_means <- rowMeans(means_by_date)

  # Two empty combinations limit autumn chlorophyll to two-way soil interactions.
  # The height and diameter figure uses the seven effects of the three plant treatments.
  supported <- weights
  if (response == "chlavg") {
    supported <- weights[1:11, ]
  }
  if (mode == "size") {
    supported <- weights[1:7, ]
  }

  # First calculate each comparison at a single date (or phenological stage).
  # Giving each date equal weight then gives the season-wide comparison.
  by_date <- lapply(times, function(time) {
    # Select the rows for just this measurement.
    date_design <- design[grid$time == time, , drop = FALSE]
    # Each row of the result now describes one treatment comparison.
    supported %*% date_design
  })
  # Sum the comparison rows across dates and divide by the number of dates.
  L <- Reduce(`+`, by_date) / length(times)
  stopifnot(max(abs(drop(L %*% beta) - drop(supported %*% cell_means))) < 1e-7)

  dates <- rep(as.Date(NA), nrow(L))
  if (mode == "temporal") {
    # Append the date-specific results below the seasonal averages.
    L <- rbind(L, do.call(rbind, by_date))
    dates <- c(dates, rep(as.Date(times), each = nrow(supported)))
  }

  # For the overall interval we average the contrasts *before* computing their
  # variance, so the model's covariance across repeated dates is included.
  V <- vcov(fit)
  # Apply the Kenward–Roger adjustment for small samples.
  adjusted <- pbkrtest::vcovAdj(fit)
  df <- vapply(seq_len(nrow(L)), function(i) {
    # Calculate degrees of freedom for this particular comparison.
    pbkrtest::Lb_ddf(L[i, , drop = FALSE], V, adjusted)
  }, numeric(1))
  # Multiply the comparison by the fitted coefficients to obtain its estimate.
  point <- drop(L %*% beta)
  # Each row of L describes one effect. Its variance is that row times the
  # adjusted coefficient covariance matrix times the same row transposed.
  effect_variance <- rowSums((L %*% adjusted) * L)
  # The 97.5th percentile gives each side of a two-sided 95% interval.
  half_width <- qt(.975, df) * sqrt(effect_variance)
  stopifnot(all(is.finite(half_width) & half_width > 0), all(is.finite(df) & df > 0))

  # Use the same species-specific standard deviation for all effects of this response.
  scale_sd <- raw_scale / response_sd
  results <- tibble(
    model = paste(species_id, response, sep = "__"),
    species = species_id,
    response = response,
    date = dates,
    term = rownames(L),
    kind = case_when(
      term %in% treatment_terms ~ "average",
      term == "robinia_precipitation_culture" ~ "three_way",
      startsWith(term, "soil_origin") ~ "soil",
      TRUE ~ "interaction"
    ),
    standardised_estimate = unname(point * scale_sd),
    kr_lower_sd = unname((point - half_width) * scale_sd),
    kr_upper_sd = unname((point + half_width) * scale_sd),
    kr_df = df,
    # Mark effects whose entire interval is positive or negative.
    kr_excludes_zero = kr_lower_sd > 0 | kr_upper_sd < 0,
    raw_estimate = unname(point * raw_scale),
    raw_lower = unname((point - half_width) * raw_scale),
    raw_upper = unname((point + half_width) * raw_scale),
    raw_units = unname(units[response]),
    response_sd = response_sd,
    display_estimate = round(standardised_estimate, 2)
  )

  # Rounding is for the seven season-wide heatmap labels only.
  results$display_estimate[1:7] <- display_effects(
    cell_means * scale_sd,
    results$standardised_estimate[1:7]
  )
  results$kr_label <- if_else(results$kr_excludes_zero, sprintf("%.2f", results$display_estimate), "")
  list(L = L, results = results, kr_covariance = adjusted)
}
