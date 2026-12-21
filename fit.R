# Fit one model, or all ten, and calculate the standardized exposure contrasts.
args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 2L || length(args) > 3L)
  stop("Usage: Rscript fit.R visits.csv MODEL [output-directory]")
source("models.R")
source("sampling.R")
selected <- if (args[2] == "all") models$model else match.arg(args[2], models$model)
out <- if (length(args) == 3L) args[3] else "results"
dir.create(out, showWarnings = FALSE, recursive = TRUE)
visits <- prepare_visits(args[1])

# Fit each selected model to its own complete-case sample using the functions in
# sampling.R.
for (name in selected) {
  spec <- models[models$model == name, ]
  d <- model_cohort(spec, visits)
  effects <- fit_model(spec, d)
  # Save the 95% HPDI and posterior probability of an increase in a CSV, and retain the
  # draw-level results and diagnostics for tables and figures.
  hpdi <- ggdist::median_hdci(effects$reported, .width = 0.95)
  p <- mean(effects$contrast > 0)
  result <- data.frame(model = name, participants = nrow(d), lower = hpdi$ymin,
                       upper = hpdi$ymax, p_increase = p)
  write.csv(result, file.path(out, paste0(name, "-effect.csv")), row.names = FALSE)
  saveRDS(effects, file.path(out, paste0(name, "-draws.rds")))
}
