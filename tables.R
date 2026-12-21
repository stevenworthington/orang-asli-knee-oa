# Effects quoted in the text and supplementary tables.
args <- commandArgs(trailingOnly = TRUE)
if (length(args) > 2L) stop("Usage: Rscript tables.R [visits.csv [results-directory]]")
source("models.R")
visits <- prepare_visits(if (length(args)) args[1] else "example-visits.csv")
out <- if (length(args) == 2L) args[2] else "results"

# Read the posterior results saved by fit.R for a named model.
read_draws <- function(model) readRDS(file.path(out, paste0(model, "-draws.rds")))

# Recreate the analytic sample for that model from the visit data.
cohort <- function(model) model_cohort(models[models$model == model, ], visits)

# Return the endpoints of the 95% highest posterior density interval for a set of draws.
interval <- function(v) as.numeric(ggdist::hdci(v, .width = 0.95))

# Summarize a contrast by its 95% HPDI and its posterior probability of exceeding the null
# value.
effect_row <- function(h, contrast, v, null = 0) {
  limits <- interval(v)
  data.frame(hypothesis = h, contrast = contrast, lower = limits[1], upper = limits[2],
             p_increase = mean(v > null))
}

# Subtract the predicted outcome at the lowest exposure from that at the highest within
# each draw.
range_contrast <- function(e) e$curve[, which.max(e$grid)] - e$curve[, which.min(e$grid)]

# Calculate the H1 and H2 contrasts across the industrialization range and the H4 leptin
# ratio per 10 kg of fat mass.
effects <- lapply(paste0("H", 1:4), read_draws)
change <- list(range_contrast(effects[[1]]), range_contrast(effects[[2]]), exp(2 * effects[[4]]$contrast))
derived <- rbind(effect_row(1, "Highest versus lowest index (probability difference)", change[[1]]),
                 effect_row(2, "Highest versus lowest index (kg)", change[[2]]),
                 effect_row(4, "10 kg more fat mass (leptin ratio)", change[[3]], 1))
write.csv(derived, file.path(out, "derived-contrasts.csv"), row.names = FALSE)

# For H1–H4, summarize how closely a straight line fits each curve and the largest absolute
# local slope across the exposure grid.
shape <- do.call(rbind, lapply(1:4, function(h) {
  e <- effects[[h]]
  centered_x <- e$grid - mean(e$grid)
  centered_y <- e$curve - rowMeans(e$curve)
  slope <- drop(centered_y %*% centered_x) / sum(centered_x^2)
  r2 <- 1 - rowSums((centered_y - outer(slope, centered_x))^2) / rowSums(centered_y^2)
  flat <- quantile(apply(abs(e$display$slope), 1, max), 0.95, names = FALSE) * if (h <= 2) 10 else 5
  limits <- interval(r2)
  data.frame(hypothesis = h, median_r_squared = median(r2), lower = limits[1], upper = limits[2],
             flatness_threshold = if (h == 4) exp(flat) else flat)
}))
write.csv(shape, file.path(out, "curve-shape.csv"), row.names = FALSE)

# Compare the H2 and H4 contrasts with measurement variability and with between-person
# variation in their respective samples.
fat_sd <- sd(cohort("H2")$fat_mass_kg)
log_leptin_sd <- sd(cohort("H4")$leptin_ln)
fat_sem <- fat_sd * sqrt(1 - 0.999)
leptin_cv <- sqrt(0.068^2 + 0.103^2)
measurement <- do.call(rbind, lapply(1:3, function(i) {
  v <- list(effects[[2]]$contrast, change[[2]], effects[[4]]$contrast)[[i]]
  leptin <- i == 3
  variability <- if (leptin) log_leptin_sd else fat_sd
  limits <- interval(if (leptin) exp(v) else v)
  standardized <- interval(v / variability)
  data.frame(contrast = c("Fat mass per 10 index units", "Fat mass across the index range",
                          "Leptin ratio per 5 kg fat mass")[i],
             lower = limits[1], upper = limits[2], measurement_reference = if (leptin) 1 + leptin_cv else fat_sem,
             between_person_sd = variability, sd_fraction_lower = standardized[1], sd_fraction_upper = standardized[2])
}))
write.csv(measurement, file.path(out, "measurement-variability.csv"), row.names = FALSE)

# Compare the primary H3 fit with two fits omitting physical activity, one in the same
# sample and one including participants who lack accelerometry.
sensitivity <- do.call(rbind, lapply(models$model[c(3, 9, 10)], function(name) {
  d <- cohort(name)
  e <- read_draws(name)
  cbind(model = name, participants = nrow(d), events = sum(d$at_least1_knee_radio),
        effect_row(3, "Probability difference per 5 kg fat mass", e$reported))
}))
write.csv(sensitivity, file.path(out, "activity-sensitivity.csv"), row.names = FALSE)
