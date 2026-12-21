# Reproduce the operating characteristics in SI Appendix, section 3.
args <- commandArgs(trailingOnly = TRUE)
if (length(args) > 2L) stop("Usage: Rscript simulation-summary.R [output-directory [repetition-directory]]")
out <- if (length(args)) args[[1]] else "results"
dir.create(out, showWarnings = FALSE, recursive = TRUE)
reps <- read.csv("simulation-repetitions.csv", stringsAsFactors = FALSE)

# Optionally summarize a complete set of regenerated repetitions using the same design as
# the archived results.
if (length(args) == 2L) {
  paths <- file.path(args[2], sprintf("repetition-%04d.csv", seq_len(nrow(reps))))
  if (!all(file.exists(paths))) stop("The repetition directory is missing ", sum(!file.exists(paths)), " rows.")
  regenerated <- do.call(rbind, lapply(paths, read.csv, stringsAsFactors = FALSE))
  id <- c("hypothesis", "outcome", "scenario", "effect", "repetition", "seed")
  if (!identical(regenerated[id], reps[id])) stop("Repetition identities do not match the plan.")
  reps <- regenerated
}

# Compute separate one-sided 95% exact binomial bounds for k events in n attempts.
binomial_bounds <- function(k, n) {
  c(lower = if (k == 0) 0 else qbeta(0.05, k, n - k + 1),
    upper = if (k == n) 1 else qbeta(0.95, k + 1, n - k))
}

# Classify the result by whether the bounds fall on one side of the tolerance or straddle
# it.
compare_bounds <- function(lower, upper, tolerance, higher_is_better) {
  if (higher_is_better) {
    if (lower >= tolerance) return("within")
    if (upper < tolerance) return("beyond")
  } else {
    if (upper <= tolerance) return("within")
    if (lower > tolerance) return("beyond")
  }
  "inconclusive"
}

# Compute false-positive rates and power over all attempts, and coverage and relative bias
# over usable signal fits.
summarize_scenario <- function(d) {
  null <- d[d$effect == "null", ]
  signal <- d[d$effect == "signal", ]
  usable <- signal[signal$usable, ]
  # Count usable fits that meet the directional threshold after rounding the posterior
  # probability to two decimal places.
  positive <- function(rows) {
    rounded <- floor(100 * rows$p_increase + 0.5 + 1e-9) / 100
    sum(rows$usable & !is.na(rounded) & rounded >= 0.95)
  }
  detected <- positive(null)
  covered <- sum(usable$lower <= usable$true_value & usable$true_value <= usable$upper)
  fp <- binomial_bounds(detected, nrow(null))
  cov <- binomial_bounds(covered, nrow(usable))
  conv <- binomial_bounds(sum(null$usable), nrow(null))
  # Divide the mean paired estimation error by the mean true signal to obtain relative bias
  # and use its Monte Carlo error for the bound.
  errors <- usable$estimate - usable$true_value
  truth <- mean(usable$true_value)
  bias <- mean(errors) / truth
  mcse <- sd(errors) / (sqrt(length(errors)) * abs(truth))
  margin <- qt(0.95, length(errors) - 1) * mcse
  data.frame(hypothesis = d$hypothesis[1], outcome = d$outcome[1], scenario = d$scenario[1],
    null_attempts = nrow(null), signal_attempts = nrow(signal),
    null_usable = sum(null$usable), signal_usable = nrow(usable),
    false_positive = detected / nrow(null), false_positive_upper = fp[["upper"]],
    false_positive_result = compare_bounds(fp[1], fp[2], 0.075, FALSE),
    coverage = covered / nrow(usable), coverage_lower = cov[["lower"]],
    coverage_result = compare_bounds(cov[1], cov[2], 0.90, TRUE),
    relative_bias = bias, bias_mcse = mcse,
    bias_result = compare_bounds(abs(bias) - margin, abs(bias) + margin, 0.10, FALSE),
    power = positive(signal) / nrow(signal), convergence = mean(null$usable),
    convergence_result = compare_bounds(conv[1], conv[2], 0.95, TRUE))
}

# Write one summary row per hypothesis, outcome, and scenario for comparison with Table S2
# and the supplementary text.
groups <- split(reps, interaction(reps$hypothesis, reps$outcome, reps$scenario, drop = TRUE))
summary_table <- do.call(rbind, lapply(groups, summarize_scenario))
summary_table <- summary_table[order(summary_table$scenario, summary_table$outcome == "symptomatic OA",
                                     summary_table$hypothesis), ]
write.csv(summary_table, file.path(out, "simulation-summary.csv"), row.names = FALSE)
