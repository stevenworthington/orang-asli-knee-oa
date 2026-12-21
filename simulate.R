# Regenerate one repetition of the simulation study using its recorded seed.

# Translate a row of the repetition table into the model name, effect scenario, and seeds
# for calibration and outcome generation.
simulation_design <- function(r) {
  h <- as.integer(sub("H", "", r$hypothesis))
  symptomatic <- r$outcome == "symptomatic OA"
  reference <- if (symptomatic && h != 1) 31008424L else
    c(35008424L, 35008424L, 27008424L, 17008424L, 33008424L)[h]
  list(h = h, model = paste0(r$hypothesis, if (symptomatic) "-symptomatic" else ""),
       reference = reference, symptomatic = symptomatic, sex_specific = r$scenario == "sex-specific",
       signal = r$effect == "signal", seed = r$seed)
}

# Express the slope of the least-squares line through the mean outcomes as a change per
# specified exposure increment.
projection <- function(x, y, increment) {
  xc <- x - mean(x)
  sum(xc * (y - mean(y))) / sum(xc^2) * increment
}

# Generate binary OA outcomes and calculate their known contrast for the supplied
# participants and communities.
binary_simulation <- function(d, spec, settings) {
  h <- settings$h
  x <- switch(as.character(h), "1" = d$industrialization_index, "3" = d$fat_mass_kg,
              "5" = d$leptin_log2)
  increment <- switch(as.character(h), "1" = 10, "3" = 5, "5" = 1)
  cf <- factor(d$community)
  # Draw community offsets for the chosen outcome. In symptomatic scenarios, assign the
  # largest community a low baseline log odds of OA.
  community_intercepts <- function(seed) {
    set.seed(seed)
    u <- rnorm(nlevels(cf), 0, if (settings$symptomatic) 1 else 0.5)
    if (settings$symptomatic) u[which.max(table(cf))] <- -2.5
    u
  }
  # Build the covariate contribution to OA probability, including the additional adjustment
  # variables in the sex-specific H5 scenario.
  covariates <- 0.5 * as.numeric(scale(d$age)) + 0.3 * as.numeric(d$sex == "male")
  if (settings$sex_specific && h == 5) {
    weights <- c(fat_mass_kg = 0.4, ad_mean_enmo_mg_0_24hr = -0.2,
                 traditional_diet_score = -0.15, smoking = 0.25, blood_draw_time = 0.1)
    for (name in names(weights)) {
      v <- d[[name]]
      if (length(unique(v)) > 2) v <- as.numeric(scale(v))
      covariates <- covariates + weights[[name]] * v
    }
  }
  # In the sex-specific scenario, set the slope for men to zero and divide the slope for
  # women by their share of the sample.
  multiplier <- if (settings$sex_specific) as.numeric(d$sex == "female") / mean(d$sex == "female") else 1
  eligible <- if (h == 5) doubling_supported(d) else rep(TRUE, nrow(d))
  # Solve for the intercept that gives the target average prevalence at the observed
  # exposures.
  intercept <- function(u, b) uniroot(function(a)
    mean(plogis(a + covariates + u[as.integer(cf)] + b * multiplier * x)) - spec$baseline,
    c(-20, 10), extendInt = "yes")$root
  # Calculate the average probability change after raising each participant's exposure by
  # the specified increment.
  mean_shift <- function(u, b, a) {
    e <- a + covariates
    if (h == 1) {
      return(mean(vapply(u, function(v) mean(plogis(e + b * multiplier * (x + increment) + v) -
                                             plogis(e + b * multiplier * x + v)), numeric(1))))
    }
    e <- a + (covariates + u[as.integer(cf)])
    mean(plogis(e + b * multiplier * (x + increment))[eligible]) -
      mean(plogis(e + b * multiplier * x)[eligible])
  }
  b <- 0
  # In signal scenarios, choose the exposure coefficient using a fixed set of reference
  # community offsets.
  if (settings$signal) {
    target <- if (settings$sex_specific) 0.05 else 0.10
    u <- community_intercepts(settings$reference)
    # Find the slope at which the average probability increase equals the target.
    objective <- function(b) mean_shift(u, b, intercept(u, b)) - target
    high <- (qlogis(min(spec$baseline + target, 0.95)) - qlogis(spec$baseline)) / increment * 20
    bracket <- exp(seq(log(1e-3), log(4 * max(high, 1)), length.out = 48))
    i <- which(vapply(bracket, objective, numeric(1)) >= 0)[1]
    if (is.na(i)) stop("The input sample does not support the specified signal.")
    b <- uniroot(objective, c(if (i == 1) 0 else bracket[i-1], bracket[i]), tol = 1e-8)$root
  }
  # Draw new community offsets for this repetition, simulate OA, and compute the
  # corresponding true contrast.
  u <- community_intercepts(settings$seed)
  a <- intercept(u, b)
  eta <- covariates + u[as.integer(cf)]
  y <- rbinom(nrow(d), 1, plogis(a + eta + b * multiplier * x))
  if (h == 5) return(list(y = y, truth = mean_shift(u, b, a)))
  grid <- if (h == 1) sort(as.numeric(tapply(x, cf, function(v) v[1]))) else display_grid(h, x)
  means <- vapply(grid, function(g) {
    if (h == 1) return(mean(vapply(u, function(v) mean(plogis(a + covariates + b * multiplier * g + v)), numeric(1))))
    mean(plogis(a + eta + b * multiplier * g))
  }, numeric(1))
  list(y = y, truth = projection(grid, means, increment))
}

# Generate fat mass for H2 or log leptin for H4 and return the true contrast on the
# reported scale.
continuous_simulation <- function(d, settings) {
  set.seed(settings$seed)
  fat <- settings$h == 2
  x <- if (fat) d$industrialization_index else d$fat_mass_kg
  variance <- log(1 + (0.92 / 1.36)^2)
  dispersion <- if (fat) sqrt(variance) else 1.64
  center <- if (fat) log(1.36) - variance / 2 else 0.64
  cf <- factor(d$community)
  offsets <- rnorm(nlevels(cf), 0, 0.5)
  community_offsets <- offsets * 0.33 * dispersion / 0.5
  u <- community_offsets[as.integer(cf)]
  covariates <- 0.3 * dispersion * as.numeric(scale(d$age)) + 0.2 * dispersion * as.numeric(d$sex == "male")
  grid <- if (fat) sort(as.numeric(tapply(x, cf, function(v) v[1]))) else display_grid(4, x)
  # Center the linear predictor for the chosen exposure slope, accounting for the lognormal
  # scale of fat mass.
  c_for <- function(b) {
    v <- covariates + b * x + u
    if (fat) log(mean(exp(v))) - variance / 2 else mean(v)
  }
  # Evaluate the mean outcome across the exposure grid and return a fat-mass difference or
  # a geometric mean leptin ratio.
  contrast_at <- function(b, ctr, group_offsets) {
    means <- vapply(grid, function(g) {
      v <- covariates + b * g
      if (fat) return(mean(vapply(group_offsets, function(uj) mean(exp(center - ctr + v + uj)), numeric(1))))
      mean(center - ctr + u + v)
    }, numeric(1))
    if (fat) projection(grid, 10 * means, 10) else exp(projection(grid, means, 5))
  }
  # Set the H2 slope using a 1 kg reference contrast and offsets with SD 0.5.
  # The realized contrast uses the scaled community offsets in the outcome model.
  b <- 0
  if (settings$signal) b <- if (fat)
    uniroot(function(v) contrast_at(v, c_for(v), offsets) - 1, c(1e-6, 0.5), extendInt = "yes")$root else log(1.5) / 5
  ctr <- c_for(b)
  lp <- center - ctr + u + (covariates + b * x)
  resid_sd <- (if (fat) 0.90 else 0.80) * dispersion
  error <- rnorm(nrow(d), 0, resid_sd) - (if (fat) resid_sd^2 / 2 else 0)
  y <- if (fat) exp(lp + error) else lp + error
  attr(y, "by_j") <- offsets
  list(y = y, truth = contrast_at(b, ctr, community_offsets))
}

# When run as a script, use the selected repetition and the supplied visit data to generate
# outcomes or fit the model.
if (sys.nframe() == 0L) {
  args <- commandArgs(trailingOnly = TRUE)
  if (length(args) < 2L || length(args) > 4L)
    stop("Usage: Rscript simulate.R visits.csv repetition-row [output-directory [generate|fit]]")
  source("models.R")
  plan <- read.csv("simulation-repetitions.csv", stringsAsFactors = FALSE)
  i <- as.integer(args[2])
  if (is.na(i) || i < 1L || i > nrow(plan)) stop("Row is outside the simulation plan.")
  out <- if (length(args) >= 3L) args[3] else "results/simulations"
  mode <- if (length(args) == 4L) match.arg(args[4], c("generate","fit")) else "fit"
  dir.create(out, showWarnings = FALSE, recursive = TRUE)
  r <- plan[i, ]
  design <- simulation_design(r)
  spec <- models[models$model == design$model, ]
  d <- model_cohort(spec, prepare_visits(args[1]))
  sim <- if (design$h %in% c(2, 4)) continuous_simulation(d, design) else binary_simulation(d, spec, design)
  d[[spec$outcome]] <- sim$y
  # In generate mode, write one outcome per participant in the model cohort.
  if (mode == "generate") {
    write.csv(data.frame(outcome = sim$y), file.path(out, sprintf("outcome-%04d.csv", i)), row.names = FALSE)
  } else {
    source("sampling.R")
    # A software installation error should stop the run before recording an attempt.
    for (pkg in c("brms", "cmdstanr", "posterior", "ggdist", "marginaleffects"))
      if (!requireNamespace(pkg, quietly = TRUE)) stop("Missing R package: ", pkg)
    cmdstanr::cmdstan_version(error_on_NA = TRUE)
    # Record a fitting failure as an unusable repetition so it still counts in the
    # simulation summary.
    result <- tryCatch(fit_model(spec, d, simulation = TRUE), error = function(e) {
      message(conditionMessage(e))
      NULL
    })
    r$true_value <- round(sim$truth, 5)
    r$usable <- !is.null(result)
    r[c("estimate","lower","upper","p_increase")] <- NA_real_
    if (r$usable) {
      s <- ggdist::median_hdci(result$reported, .width = 0.95)
      r[c("estimate","lower","upper")] <- round(c(s$y, s$ymin, s$ymax), 5)
      r$p_increase <- mean(result$contrast > 0)
    }
    # Write the complete result under its repetition number so an interrupted write cannot
    # leave a partial result there.
    dest <- file.path(out, sprintf("repetition-%04d.csv", i))
    temp <- tempfile(tmpdir = out)
    write.csv(r, temp, row.names = FALSE)
    if (!file.rename(temp, dest)) stop("Could not write ", dest)
  }
}
