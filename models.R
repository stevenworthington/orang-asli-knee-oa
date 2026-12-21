# Shared model specifications and functions for constructing samples, priors, and contrasts.

visit_fields <- c(
  "rid", "date", "community", "industrialization_index", "sex", "age",
  "height_standing", "weight", "body_fat", "ad_mean_enmo_mg_0_24hr",
  "traditional_diet_score", "smoking", "subsistence_score", "pregnant_yn",
  "blood_draw_time", "final_leptin_pg_ml", "at_least1_knee_radio", "at_least1_knee_sympto"
)

# Select one visit per participant and derive the measures of fat mass, lean mass, and
# leptin used in the models.
prepare_visits <- function(path, exclude_pregnancy = TRUE) {
  visits <- read.csv(path, na.strings = c("", "NA"), check.names = FALSE)
  # For repeat visits, count nonmissing values across the 18 analysis fields.
  # When two visits are equally complete, keep the earlier one.
  visits <- visits[visit_fields]
  visits <- visits[order(visits$rid, -rowSums(!is.na(visits)), visits$date), ]
  d <- visits[!duplicated(visits$rid), ]
  if (exclude_pregnancy) d <- d[is.na(d$pregnant_yn) | d$pregnant_yn != 1, ]
  d$sex <- factor(d$sex, levels = c("female", "male"))
  d$community <- factor(d$community)
  baseline <- if ("Simulated 01" %in% levels(d$community)) "Simulated 01" else "Petoh"
  d$community <- relevel(d$community, ref = baseline)
  d$fat_mass_kg <- d$body_fat / 100 * d$weight
  d$fat_mass_10 <- d$fat_mass_kg / 10
  d$lean_mass_kg <- d$weight - d$fat_mass_kg
  # Convert the assay values to ng/mL before taking logs. A one-unit increase in log2
  # leptin represents a doubling.
  d$leptin_ng_ml <- d$final_leptin_pg_ml / 1000
  d$leptin_ln <- log(d$leptin_ng_ml)
  d$leptin_log2 <- log2(d$leptin_ng_ml)
  d
}

# Each row selects an outcome and a hypothesis formula. For binary outcomes, the baseline
# probability centers the intercept priors and sets the mean prevalence in simulations.
models <- data.frame(
  model = c("H1", "H2", "H3", "H4", "H5", "H1-symptomatic", "H3-symptomatic", "H5-symptomatic",
            "H3-without-activity-same-sample", "H3-without-activity-expanded-sample"),
  hypothesis = c(1, 2, 3, 4, 5, 1, 3, 5, 3, 3),
  outcome = c("at_least1_knee_radio", "fat_mass_10", "at_least1_knee_radio", "leptin_ln",
              "at_least1_knee_radio", rep("at_least1_knee_sympto", 3), rep("at_least1_knee_radio", 2)),
  baseline = c(0.3135, NA, 0.3434, NA, 0.4957, 0.168, 0.1841, 0.2522, 0.3434, 0.3266),
  stringsAsFactors = FALSE
)

# Build the formula for one model. H1 and H2 use community random intercepts, while H3–H5
# include a coefficient for each community.
model_formula <- function(spec) {
  rhs <- switch(as.character(spec$hypothesis),
    "1" =, "2" = ~ s(age, k = 5) + s(industrialization_index, by = sex, k = 4) + sex + (1 | community),
    "3" = ~ 0 + community + s(age, k = 5) +
      I(10.58665 * (1 - exp(-(fat_mass_kg - 1.355) / 10.58665))) + fat_mass_kg +
      lean_mass_kg + sex + ad_mean_enmo_mg_0_24hr + traditional_diet_score + smoking +
      subsistence_score + I(10.58665 * (1 - exp(-(fat_mass_kg - 1.355) / 10.58665))):sex + fat_mass_kg:sex,
    "4" = ~ 0 + community + s(age, k = 5) + s(fat_mass_kg, by = sex, k = 4) + sex +
      ad_mean_enmo_mg_0_24hr + traditional_diet_score + smoking + blood_draw_time,
    "5" = ~ 0 + community + s(age, k = 5) + s(leptin_log2, by = sex, k = 5) +
      s(fat_mass_kg, k = 4) + sex + ad_mean_enmo_mg_0_24hr + traditional_diet_score + smoking + blood_draw_time)
  if (startsWith(spec$model, "H3-without"))
    rhs <- update(rhs, ~ . - ad_mean_enmo_mg_0_24hr)
  as.formula(call("~", as.name(spec$outcome), rhs[[2]]), env = environment(rhs))
}

# Keep participants with complete data for this model. The same-sample H3 sensitivity
# analysis still requires an activity measurement so its participants match the primary
# fit.
model_cohort <- function(spec, visits) {
  variables <- all.vars(model_formula(spec))
  if (spec$model == "H3-without-activity-same-sample")
    variables <- c(variables, "ad_mean_enmo_mg_0_24hr")
  d <- droplevels(visits[complete.cases(visits[, variables]), , drop = FALSE])
  if (spec$hypothesis %in% c(4, 5)) {
    baseline <- if ("Simulated 02" %in% levels(d$community)) "Simulated 02" else "Tual (B)"
    d$community <- relevel(d$community, ref = baseline)
  }
  d
}

# A doubling is supported if it is at or below both the sample's 97.5th percentile
# and the fitted value plus 1.96 residual standard deviations, all on the log2 scale.
doubling_supported <- function(d) {
  support <- lm(leptin_log2 ~ fat_mass_kg + sex + age + community, data = d)
  doubled <- d$leptin_log2 + 1
  unname(doubled <= quantile(d$leptin_log2, 0.975) &
           doubled <= fitted(support) + 1.96 * sigma(support))
}

# Combine the formula, outcome distribution, and coefficient priors for a fit to this
# analytic sample.
model_definition <- function(spec, d) {
  h <- spec$hypothesis
  family <- switch(as.character(h), "2" = brms::lognormal(), "4" = gaussian(), brms::bernoulli())
  formula <- brms::bf(model_formula(spec), family = family)
  defaults <- brms::get_prior(formula, data = d)
  coefs <- defaults$coef[defaults$class == "b" & defaults$coef != ""]
  standata <- brms::make_standata(formula, data = d)
  # Spline basis columns and ordinary predictors share the same scaling rule.
  X <- do.call(cbind, lapply(standata[intersect(c("X", "Xs"), names(standata))], as.matrix))
  is_binary <- h %in% c(1, 3, 5)
  exposure <- c("industrialization_index", "industrialization_index", "fat_mass_kg",
                "fat_mass_kg", "leptin_log2")[h]
  dispersion <- switch(as.character(h), "2" = sqrt(log1p((0.92 / 1.36)^2)), "4" = 1.64, 1)
  center <- switch(as.character(h), "2" = log(1.36) - dispersion^2 / 2, "4" = 0.64,
                   qlogis(spec$baseline))
  adjustment_scale <- c(1, 0.35, 0.5, 0.2, 0.375)[h] * dispersion
  exposure_scale <- c(1, 0.225, 1, 0.5, 1.5)[h] * dispersion
  # Format the normal and exponential distributions as prior specifications that brms can
  # read.
  normal <- function(mu, sd) sprintf("normal(%.8g, %.8g)", mu, sd)
  exponential <- function(rate) sprintf("exponential(%.8g)", rate)
  # Center community coefficients on the outcome baseline and other coefficients on zero.
  # Scale continuous predictor coefficients by their design-column standard deviations.
  pieces <- lapply(coefs, function(cf) {
    if (startsWith(cf, "community")) {
      prior <- if (is_binary) sprintf("logistic(%.8g, 1)", center) else normal(center, 0.22 * dispersion)
    } else {
      x <- X[, cf]
      scale <- if (grepl(exposure, cf, fixed = TRUE)) exposure_scale else adjustment_scale
      prior_sd <- if (length(unique(x)) <= 2L) {
        if (is_binary) 1 else scale
      } else scale / sd(x)
      prior <- normal(0, prior_sd)
    }
    brms::set_prior(prior, class = "b", coef = cf)
  })
  priors <- do.call(c, pieces)
  # Add priors for the intercept and the sources of variation present in this model.
  if ("Intercept" %in% defaults$class) {
    intercept_sd <- if (is_binary) 1 else 0.5 * dispersion
    priors <- priors + brms::set_prior(normal(center, intercept_sd), class = "Intercept")
  }
  smooth_rate <- if (h == 2) 8 / dispersion else 2 / dispersion
  priors <- priors + brms::set_prior(exponential(smooth_rate), class = "sds")
  if ("sd" %in% defaults$class) {
    rate <- if (is_binary) 1 else 1 / (0.15 * dispersion)
    priors <- priors + brms::set_prior(exponential(rate), class = "sd")
  }
  if (!is_binary) {
    fraction <- if (h == 2) 0.90 else 0.65
    residual <- sprintf("lognormal(%.8g, %.8g)", log(fraction * dispersion), log(1.54) / qnorm(0.99))
    priors <- priors + brms::set_prior(residual, class = "sigma")
  }
  list(formula = formula, prior = priors)
}

# Predict the mean outcome at each exposure value for each draw, averaging over the
# sample's covariates. For H1 and H2, give the fitted communities equal weight under the
# same age and sex distribution.
average_curve <- function(fit, spec, d, grid) {
  h <- spec$hypothesis
  industrialization <- h %in% c(1, 2)
  exposure <- c("industrialization_index", "industrialization_index", "fat_mass_kg",
                "fat_mass_kg", "leptin_log2")[h]
  if (industrialization) {
    intercepts <- brms::ranef(fit, summary = FALSE)$community[, , "Intercept", drop = TRUE]
    if (h == 2) sigma <- as.data.frame(fit, variable = "sigma")$sigma
  }
  avg <- lapply(grid, function(level) {
    nd <- d
    nd[[exposure]] <- level
    if (!industrialization)
      return(rowMeans(brms::posterior_epred(fit, newdata = nd)))
    eta <- brms::posterior_linpred(fit, newdata = nd, re_formula = NA)
    if (h == 2) {
      # Arithmetic mean of a lognormal response, in kilograms.
      return(10 * rowMeans(exp(eta + sigma^2 / 2)) * rowMeans(exp(intercepts)))
    }
    risks <- matrix(0, nrow(eta), ncol(eta))
    for (j in seq_len(ncol(intercepts))) risks <- risks + plogis(eta + intercepts[, j]) / ncol(intercepts)
    rowMeans(risks)
  })
  do.call(cbind, avg)
}

# Calculate the reported contrast for each draw using the exposure increment for the
# hypothesis.
model_effect <- function(fit, spec, d) {
  h <- spec$hypothesis
  # For H5, average the change in OA probability over participants for whom a doubling of
  # leptin is supported.
  if (h == 5) {
    eligible <- d[doubling_supported(d), , drop = FALSE]
    comparisons <- marginaleffects::avg_comparisons(fit, variables = list(leptin_log2 = 1),
                                                     newdata = eligible)
    delta <- marginaleffects::posterior_draws(comparisons)$draw
    return(list(contrast = delta, reported = delta))
  }
  industrialization <- h %in% c(1, 2)
  exposure <- if (industrialization) "industrialization_index" else "fat_mass_kg"
  x <- d[[exposure]]
  if (industrialization) {
    # Give each community equal weight, retaining duplicate index values.
    grid <- sort(vapply(split(x, d$community), function(v) unique(v), numeric(1)))
  } else {
    q <- unname(quantile(x, c(0.025, 0.975)))
    grid <- seq(q[1], q[2], length.out = 51)
  }
  # Fit a straight line to each exposure–response curve and scale its slope to 10 index
  # units or 5 kg. Exponentiate the H4 contrast to obtain a geometric mean ratio.
  curve <- average_curve(fit, spec, d, grid)
  centered <- grid - mean(grid)
  increment <- if (industrialization) 10 else 5
  contrast <- drop(curve %*% centered) * increment / sum(centered^2)
  list(grid = unname(grid), curve = curve, contrast = contrast,
       reported = if (h == 4) exp(contrast) else contrast)
}

# Choose the range and spacing of exposure values used to display each curve.
display_grid <- function(h, x) {
  limits <- quantile(x, if (h <= 2) c(0.01, 0.99) else c(0.025, 0.975))
  seq(limits[1], limits[2], length.out = if (h <= 2) 41L else 51L)
}

# Prepare the exposure–response curves, local slopes, and observed exposure information for
# Figures S7–S9.
display_curves <- function(fit, spec, d, effects) {
  h <- spec$hypothesis
  if (h <= 2) {
    by_community <- split(d$industrialization_index, d$community, drop = TRUE)
    index <- vapply(by_community, function(x) x[1], numeric(1))
    grid <- display_grid(h, index)
    curve <- average_curve(fit, spec, d, grid)
    # Estimate the local slope at each interior index value from its two neighboring
    # predictions.
    middle <- seq.int(2, length(grid) - 1)
    slope <- sweep(curve[, middle + 1L, drop = FALSE] - curve[, middle - 1L, drop = FALSE],
                   2, grid[middle + 1L] - grid[middle - 1L], "/")
    # Predict each community at its own index using the same sample distribution of age and
    # sex for every community.
    points <- lapply(names(index), function(j) {
      nd <- d
      nd$community <- factor(rep(j, nrow(d)), levels = levels(d$community))
      nd$industrialization_index <- index[[j]]
      y <- rowMeans(brms::posterior_epred(fit, newdata = nd))
      if (h == 2) y <- 10 * y
      interval <- ggdist::median_hdci(y, .width = 0.95)
      data.frame(x = index[[j]], n = length(by_community[[j]]), med = interval$y,
                 lo = interval$ymin, hi = interval$ymax)
    })
    return(list(grid = grid, curve = curve, slope = slope,
                communities = do.call(rbind, points)))
  }
  grid <- effects$grid
  # Average individual derivatives at each grid point, retaining the community terms.
  nd <- marginaleffects::datagrid(model = fit, grid_type = "counterfactual", fat_mass_kg = grid)
  # Limit memory while retaining every posterior draw in its original order.
  draw_ids <- seq_along(effects$reported)
  batches <- split(draw_ids, ceiling(draw_ids / 500L))
  slopes <- lapply(batches, function(ids) {
    estimates <- marginaleffects::avg_slopes(fit, variables = "fat_mass_kg", newdata = nd,
                                             by = "fat_mass_kg", draw_ids = ids)
    s <- marginaleffects::posterior_draws(estimates)
    s <- s[order(s$fat_mass_kg, s$drawid), ]
    matrix(s$draw, ncol = length(grid))
  })
  list(grid = grid, curve = effects$curve, slope_grid = grid,
       slope = do.call(rbind, slopes), exposure = d$fat_mass_kg)
}
