# Extract performance metrics and supporting parameters from one saved model.

# Recover the random-intercept and residual variances ----

variance_table <- function(fit) {
  if (inherits(fit, "merMod")) {
    # The plant models store a separate variance for each grouping level.
    components <- as.data.frame(VarCorr(fit))
    stopifnot(all(is.na(components$var2)))  # The study fits random intercepts only.

    return(transmute(
      components,
      group = grp,
      parameter = if_else(grp == "Residual", "Residual", var1),
      variance = vcov,
      standard_deviation = sdcor,
      component = if_else(grp == "Residual", "Residual", "Random intercept")
    ))
  }

  # For the nlme soil-water fit, the matrices are relative to the residual
  # variance. Extract them directly because the printed summary rounds them.
  random_structure <- fit$modelStruct$reStruct
  rows <- lapply(rev(seq_along(random_structure)), function(i) {
    covariance <- as.matrix(nlme::pdMatrix(random_structure[[i]])) * fit$sigma^2
    stopifnot(nrow(covariance) == 1L)

    tibble(
      group = names(random_structure)[i],
      parameter = rownames(covariance),
      variance = diag(covariance),
      standard_deviation = sqrt(diag(covariance)),
      component = "Random intercept"
    )
  })

  residual <- tibble(
    group = "Residual", parameter = "Residual",
    variance = fit$sigma^2, standard_deviation = fit$sigma,
    component = "Residual"
  )
  bind_rows(rows, residual)
}


# Read a model with its estimation data ----

extract_one <- function(job) {
  object <- readRDS(job$file)
  fit <- object$fit
  data <- object$data

  # Confirm that the height and diameter fits cover the eight growth rounds.
  if (job$category == "Additional temporal growth model") {
    stopifnot(nlevels(data$date) == 8L)
  }

  is_lme4 <- inherits(fit, "merMod")
  stopifnot(is_lme4 || inherits(fit, "lme"))


  # Use the same coefficient order as the model matrix.
  beta <- if (is_lme4) fixef(fit) else nlme::fixef(fit)

  # Predict from fixed effects alone and from the full model ----

  # The model classes use different arguments for the same two predictions.
  # The conditional prediction includes the fitted group intercepts.
  if (is_lme4) {
    observed <- getME(fit, "y")
    # Predict using the treatment and design terms only.
    marginal <- as.numeric(predict(fit, re.form = NA))
    # Add the group-specific intercepts estimated from these observations.
    conditional <- as.numeric(fitted(fit))
    design <- getME(fit, "X")
    group_counts <- vapply(getME(fit, "flist"), nlevels, integer(1))

    method <- if (isREML(fit)) "REML" else "ML"
    convergence <- paste(fit@optinfo$conv$opt, collapse = ";")
    optimizer_notes <- paste(fit@optinfo$conv$lme4$messages, collapse = " | ")
    singular <- isSingular(fit)
  } else {
    observed <- data$y
    # Predict using the treatment and design terms only.
    marginal <- as.numeric(predict(fit, newdata = data, level = 0))
    # Add the group-specific intercepts estimated from these observations.
    conditional <- as.numeric(predict(fit, newdata = data, level = ncol(fit$groups)))
    # Translate each treatment combination into a row of coefficient multipliers.
    design <- model.matrix(
      delete.response(terms(formula(fit))), data,
      contrasts.arg = fit$contrasts
    )
    group_counts <- vapply(
      data[c("roof_group", "boxlabel")], function(x) length(unique(x)), integer(1)
    )

    method <- fit$method
    convergence <- "Saved converged fit"
    optimizer_notes <- ""
    singular <- NA
  }

  variance <- variance_table(fit)
  stopifnot(
    nrow(variance) == length(group_counts) + 1L,
    all(is.finite(variance$variance)), all(variance$variance >= 0),
    nrow(data) == nobs(fit), length(observed) == nobs(fit),
    max(abs(drop(design %*% beta) - marginal)) < 1e-8
  )


  # Calculate R² and RMSE ----

  # For these Gaussian models, the total variance is the sum of the fixed,
  # random-intercept and residual contributions. Include boundary estimates.
  fixed_variance <- var(marginal)
  # Sum the variances for the grouping levels in this model.
  random_variance <- sum(variance$variance[variance$component != "Residual"])
  residual_variance <- sigma(fit)^2
  total_variance <- fixed_variance + random_variance + residual_variance

  # Square the prediction errors, average them and return to the response scale.
  marginal_rmse <- sqrt(mean((observed - marginal)^2))
  conditional_rmse <- sqrt(mean((observed - conditional)^2))


  # Recover the original response scale for reporting errors ----

  scale_factor <- NA_real_
  offset <- NA_real_
  model_units <- "Standardised response (SD)"

  if (job$response == "swc") {
    scale_factor <- 1
    offset <- 0
    raw_units <- "SWC (%)"
    model_units <- raw_units
  } else if (job$response == "size_adjusted_root_mass") {
    # This model uses log grams. A single multiplier cannot convert its
    # prediction errors back to grams.
    model_units <- "Natural log of root dry mass (g)"
    raw_units <- "g (log-transformed model)"
  } else {
    stopifnot(
      all(is.finite(data$y_org)),
      isTRUE(all.equal(unname(observed), unname(data$y)))
    )
    # Convert a one-unit change on the model scale to the original measurement units.
    scale_factor <- cov(data$y_org, observed) / var(observed)
    offset <- mean(data$y_org) - scale_factor * mean(observed)
    stopifnot(
      scale_factor > 0,
      max(abs(data$y_org - offset - scale_factor * observed)) < 1e-8
    )

    raw_units <- unique(object$results$raw_units)
    stopifnot(length(raw_units) == 1L)
    if (abs(scale_factor - 1) < 1e-10 && abs(offset) < 1e-10) {
      model_units <- raw_units
    }
  }


  # Assemble the performance and parameter tables ----

  if ("measurement_date" %in% names(data)) {
    dates <- as.Date(data$measurement_date)
  } else if ("date" %in% names(data)) {
    dates <- as.Date(as.character(data$date))
  } else {
    dates <- as.Date(character())
  }

  reference_shoot_g <- NA_real_
  if (job$response == "size_adjusted_root_mass") {
    reference_shoot_g <- median(exp(log(data$shoot_biomass) - data$log_shoot_centered))
  }

  correlation_structure <- "None"
  if (!is_lme4 && !is.null(fit$modelStruct$corStruct)) {
    correlation_structure <- paste(deparse(formula(fit$modelStruct$corStruct)), collapse = " ")
  }

  metrics <- tibble(
    n = nobs(fit),
    fixed_coefficients = length(beta),
    fixed_rank = qr(design)$rank,
    likelihood_parameters = attr(logLik(fit), "df"),
    method, model_units,
    original_units = raw_units,
    raw_scale_factor = scale_factor,
    raw_center_offset = offset,

    R2_marginal = fixed_variance / total_variance,
    R2_conditional = (fixed_variance + random_variance) / total_variance,
    RMSE_marginal_model_scale = marginal_rmse,
    RMSE_conditional_model_scale = conditional_rmse,
    RMSE_marginal_original_units = marginal_rmse * scale_factor,
    RMSE_conditional_original_units = conditional_rmse * scale_factor,

    variance_fixed_model_scale = fixed_variance,
    variance_random_model_scale = random_variance,
    variance_residual_model_scale = residual_variance,
    residual_SD_model_scale = sigma(fit),
    AIC_saved_method = AIC(fit),
    BIC_saved_method = BIC(fit),
    logLik_saved_method = as.numeric(logLik(fit)),

    blocks = if ("block" %in% names(data)) n_distinct(data$block) else NA_integer_,
    roofs = if ("roof_group" %in% names(data)) n_distinct(data$roof_group) else NA_integer_,
    containers = if ("boxlabel" %in% names(data)) n_distinct(data$boxlabel) else NA_integer_,
    trees = if ("tree_id" %in% names(data)) n_distinct(data$tree_id) else NA_integer_,
    measurement_dates = if (length(dates)) length(unique(dates)) else NA_integer_,
    first_measurement = if (length(dates)) min(dates) else as.Date(NA),
    last_measurement = if (length(dates)) max(dates) else as.Date(NA),

    singular_default_lme4 = singular,
    convergence, optimizer_notes, reference_shoot_g,
    formula = gsub("\\bculture\\b", "stand", paste(deparse(formula(fit)), collapse = " ")),
    random_groups = paste(paste(names(group_counts), group_counts, sep = "="), collapse = "; "),
    correlation_structure
  )

  # Keep the model name beside its diagnostics to make each row traceable.
  bind_cols(select(job, -file), metrics)
}
