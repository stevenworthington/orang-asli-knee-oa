# Joint prior predictions on the exposure, effect, and marginal outcome scales in Figure S6.
args <- commandArgs(trailingOnly = TRUE)
if (length(args) > 3L) stop("Usage: Rscript priors.R [visits.csv [results-directory [H1|H2|H3|H4|H5]]]")
source("models.R")
input <- if (length(args)) args[1] else "example-visits.csv"
visits <- prepare_visits(input)
selected <- if (length(args) == 3L) match(match.arg(args[3], paste0("H", 1:5)), paste0("H", 1:5)) else 1:5
out <- if (length(args) >= 2L) args[2] else "results"
dir.create(out, recursive = TRUE, showWarnings = FALSE)
set.seed(8424)
cores <- min(4L, as.integer(Sys.getenv("MC_CORES", "4")))
if (!is.finite(cores) || cores < 1L) stop("MC_CORES must be a positive integer.")

# Draw jointly from the model priors at the sample's observed covariate values, without
# conditioning on its outcomes.
sample_priors <- function(spec, d) {
  def <- model_definition(spec, d)
  brms::brm(def$formula, data = d, prior = def$prior, backend = "cmdstanr",
                   sample_prior = "only", chains = 4, cores = cores, iter = 3000, warmup = 1000,
                   control = list(adapt_delta = 0.999, max_treedepth = 20), seed = 8424, refresh = 0)
}

# Compare observed outcome summaries with prior predictions and check for impossible
# values. For binary outcomes, also measure how often predicted probabilities approach zero
# or one.
check_predictions <- function(fit, d, spec) {
  h <- spec$hypothesis
  y <- d[[spec$outcome]]
  yr <- brms::posterior_predict(fit, ndraws = 400)
  binary <- h %in% c(1, 3, 5)
  stats <- if (binary) list(prevalence = mean) else list(median = median, iqr = IQR, min = min, max = max)
  tails <- vapply(stats, function(f) mean(apply(yr, 1, f) >= f(y)), numeric(1))
  outside <- if (binary) mean(!(yr %in% c(0, 1))) else if (h == 2) mean(yr <= 0) else 0
  piling <- NA_real_
  if (binary) {
    probabilities <- brms::posterior_epred(fit, ndraws = 400)
    piling <- median(rowMeans(probabilities < 0.01 | probabilities > 0.99))
  }
  # Combine the predictive checks with divergence counts and R-hat to summarize the
  # prior-only fit.
  sm <- posterior::summarise_draws(posterior::as_draws_array(fit), "rhat")
  nuts <- brms::nuts_params(fit)
  div <- sum(nuts$Value[nuts$Parameter == "divergent__"])
  max_rhat <- max(sm$rhat, na.rm = TRUE)
  data.frame(model = spec$model, participants = nrow(d), statistic = names(tails), tail_probability = tails,
             outside_support = outside, median_extreme_probability_fraction = piling,
             divergences = div, maximum_rhat = max_rhat,
             passes = all(is.finite(tails) & tails >= 0.01 & tails <= 0.99) && outside == 0 &&
               (!binary || piling <= 0.50) && div == 0 && max_rhat <= 1.01)
}

# Assemble the exposure–response curves, contrast distributions, and replicated sample
# means plotted in each row of Figure S6.
for (h in selected) {
  spec <- models[h, ]
  posterior <- readRDS(file.path(out, paste0(spec$model, "-draws.rds")))
  interval <- round(ggdist::hdci(posterior$reported, .width = 0.95), 4)
  d <- model_cohort(spec, visits)
  fit <- sample_priors(spec, d)
  x <- if (h <= 2) vapply(split(d$industrialization_index, d$community), function(v) v[1], numeric(1))
       else if (h == 5) d$leptin_log2 else d$fat_mass_kg
  grid <- display_grid(h, x)
  curves <- average_curve(fit, spec, d, grid)
  keep <- sort(sample.int(nrow(curves), 60))
  cv <- data.frame(drawid = rep(keep, times = length(grid)),
                   draw = as.vector(curves[keep, , drop = FALSE]), x = rep(grid, each = length(keep)))
  if (h == 4) cv$draw <- exp(cv$draw)
  if (h == 5) cv$x <- 2^cv$x
  # Keep the prior effect draws and replicated means alongside the posterior interval from
  # the observed-outcome fit.
  induced <- model_effect(fit, spec, d)$reported
  yr <- brms::posterior_predict(fit, ndraws = 400)
  factor <- if (h == 2) 10 else 1
  row <- list(h = paste0("h", h), curves = cv, induced = induced[is.finite(induced)],
       null = as.integer(h == 4), ratio = h == 4, post_lo = interval[1], post_hi = interval[2],
       ppd = factor * rowMeans(yr), obs = factor * mean(d[[spec$outcome]]), logx = h == 5, logy = h == 4)
  saveRDS(row, file.path(out, paste0(spec$model, "-prior.rds")))
  # For the separate H1 and H2 outcome checks, include participants with a pregnancy flag.
  # The panels in Figure S6 use the primary analytic samples.
  check_data <- if (h <= 2) model_cohort(spec, prepare_visits(input, exclude_pregnancy = FALSE)) else d
  check_fit <- if (nrow(d) == nrow(check_data)) fit else sample_priors(spec, check_data)
  checks <- check_predictions(check_fit, check_data, spec)
  checks$prior_p_increase <- mean(row$induced > row$null)
  write.csv(checks, file.path(out, paste0(spec$model, "-prior-checks.csv")), row.names = FALSE)
}
