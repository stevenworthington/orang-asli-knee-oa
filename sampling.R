# Shared sampling settings and functions called by fit.R and by simulate.R when a model fit
# is requested.
options(brms.backend = "cmdstanr", marginaleffects_posterior_interval = "hdi",
        marginaleffects_posterior_center = "median")
cores <- as.integer(Sys.getenv("MC_CORES", "4"))
if (is.na(cores) || cores < 1L) stop("MC_CORES must be a positive integer.")
cores <- min(10L, cores)

# Count divergences and treedepth hits. Report the lowest energy mixing statistic across
# chains, the highest R-hat, and the lowest bulk and tail effective sample sizes.
diagnostics <- function(fit, depth) {
  pars <- brms::nuts_params(fit)
  sm <- posterior::summarise_draws(posterior::as_draws_array(fit), "rhat", "ess_bulk", "ess_tail")
  energy <- subset(pars, Parameter == "energy__")
  bfmi <- vapply(split(energy$Value, energy$Chain),
                 function(v) sum(diff(v)^2) / sum((v - mean(v))^2), numeric(1))
  c(divergences = sum(pars$Value[pars$Parameter == "divergent__"]),
    bfmi = min(bfmi), rhat = max(sm$rhat, na.rm = TRUE),
    bulk_ess = min(sm$ess_bulk, na.rm = TRUE), tail_ess = min(sm$ess_tail, na.rm = TRUE),
    depth_hits = sum(pars$Value[pars$Parameter == "treedepth__"] >= depth))
}

# Compare summaries of the observed outcomes with the same summaries from replicated
# datasets. Each value is the fraction of replicates at or above the observed summary.
predictive_check <- function(fit, spec, d) {
  reps <- brms::posterior_predict(fit, ndraws = 1000)
  observed <- d[[spec$outcome]]
  if (spec$hypothesis %in% c(2, 4)) {
    measures <- list(mean = mean, sd = sd, skew = function(x) mean(((x - mean(x)) / sd(x))^3))
  } else {
    exposure <- switch(as.character(spec$hypothesis), "1" = d$industrialization_index,
                       "3" = d$fat_mass_kg, "5" = d$leptin_log2)
    limits <- quantile(exposure, c(1/3, 2/3))
    measures <- list(prevalence = mean,
      sex_gap = function(x) mean(x[d$sex == "female"]) - mean(x[d$sex == "male"]),
      exposure_gradient = function(x) mean(x[exposure >= limits[2]]) - mean(x[exposure <= limits[1]]))
  }
  vapply(measures, function(f) mean(apply(reps, 1L, f) >= f(observed)), numeric(1))
}

# Fit one model and calculate its effect draws after checking sampling diagnostics.
# Observed-outcome fits also return posterior predictive checks and, for H1–H4, curves for
# the figures.
fit_model <- function(spec, d, simulation = FALSE) {
  chains <- if (simulation) 4L else 10L
  cores <- min(chains, cores)
  def <- model_definition(spec, d)
  set.seed(8424)
  fit <- brms::brm(def$formula, data = d, prior = def$prior, backend = "cmdstanr",
                   chains = chains, cores = cores, iter = if (simulation) 2000 else 7000,
                   warmup = if (simulation) 1000 else 2000, thin = if (simulation) 1 else 5,
                   control = list(adapt_delta = 0.999, max_treedepth = 20),
                   seed = 8424, save_pars = brms::save_pars(all = !simulation), refresh = 0)
  # Stop immediately for divergences or poor energy mixing. Other diagnostic failures allow
  # one longer fit with a higher treedepth limit.
  for (attempt in 1:2) {
    depth <- if (attempt == 1L) 20L else 25L
    diag <- diagnostics(fit, depth)
    if (diag["divergences"] > 0 || diag["bfmi"] < 0.2)
      stop(spec$model, " has divergent transitions or low E-BFMI.")
    effects <- model_effect(fit, spec, d)
    mcse <- posterior::mcse_median(effects$contrast) / sd(effects$contrast)
    if (diag["rhat"] < 1.01 && diag["bulk_ess"] >= 400 && diag["tail_ess"] >= 400 &&
        diag["depth_hits"] == 0 && mcse <= 0.05) break
    if (attempt == 2L) stop(spec$model, " has unresolved sampling diagnostics.")
    fit <- stats::update(fit, newdata = d, recompile = FALSE, warmup = 4000, iter = 14000,
                         thin = 5, chains = chains, cores = cores, refresh = 0,
                         control = list(adapt_delta = 0.999, max_treedepth = 25))
  }
  if (simulation) return(effects)
  if (spec$model %in% paste0("H", 1:4)) effects$display <- display_curves(fit, spec, d, effects)
  effects$diagnostics <- c(diag, mcse_over_sd = mcse, attempts = attempt)
  tails <- predictive_check(fit, spec, d)
  effects$predictive_tail_probability <- tails
  count <- sum(!is.finite(tails) | tails < 0.01 | tails > 0.99)
  effects$predictive_assessment <- c("ok", "caveat", "specification failure")[min(3, count + 1)]
  effects
}
