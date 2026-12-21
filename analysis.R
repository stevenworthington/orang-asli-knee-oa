# Participant-level summaries for the main text and supplement.
args <- commandArgs(trailingOnly = TRUE)
if (length(args) > 2L)
  stop("Usage: Rscript analysis.R [visits.csv [output-directory]]")
source("models.R")
input <- if (length(args)) args[1] else "example-visits.csv"
visits <- prepare_visits(input)
out <- if (length(args) == 2L) args[2] else "results"
dir.create(out, recursive = TRUE, showWarnings = FALSE)

# Form the sample for each model and use the H1 sample for the overall participant
# description.
samples <- lapply(seq_len(nrow(models)), function(i) model_cohort(models[i, ], visits))
names(samples) <- models$model
cohort <- samples$H1
cohort$bmi <- cohort$weight / (cohort$height_standing / 100)^2

# Return the minimum, quartiles, median, and maximum among measured values.
quantiles <- function(x) {
  stats::quantile(x, c(0, 0.25, 0.5, 0.75, 1), names = FALSE, na.rm = TRUE)
}

# Attach the number of nonmissing measurements to the five-number summary.
describe <- function(x) {
  q <- quantiles(x)
  data.frame(n = sum(!is.na(x)), minimum = q[1], q1 = q[2], median = q[3], q3 = q[4], maximum = q[5])
}

# Count participants, communities, and knee OA cases by model, including the number
# eligible for the H5 doubling contrast.
sample_counts <- do.call(rbind, lapply(names(samples), function(name) {
  d <- samples[[name]]
  data.frame(model = name, participants = nrow(d), communities = length(unique(d$community)),
    women = sum(d$sex == "female"), radiographic_OA = sum(d$at_least1_knee_radio),
    symptomatic_OA = sum(d$at_least1_knee_sympto),
    supported_doubling = if (startsWith(name, "H5")) sum(doubling_supported(d)) else NA_integer_)
}))
write.csv(sample_counts, file.path(out, "sample-counts.csv"), row.names = FALSE)

measures <- c("age", "height_standing", "weight", "fat_mass_kg", "lean_mass_kg", "body_fat")

# Combine the summaries for a set of measurements, retaining the name of each measure.
describe_measures <- function(d, vars) {
  do.call(rbind, lapply(vars, function(v) cbind(measure = v, describe(d[[v]]))))
}

# Summarize age and fat mass for each sample, adding the adiposity or leptin measures
# relevant to that sample.
sample_measures <- do.call(rbind, lapply(names(samples), function(name) {
  d <- samples[[name]]
  vars <- c("age", "fat_mass_kg")
  if (name == "H1") {
    d <- cohort
    vars <- c(vars, "bmi", "body_fat")
  }
  if (startsWith(name, "H4") || startsWith(name, "H5")) vars <- c(vars, "leptin_ng_ml")
  cbind(model = name, describe_measures(d, vars))
}))
write.csv(sample_measures, file.path(out, "sample-measures.csv"), row.names = FALSE)

# Describe age and body measurements within five bands of the community industrialization
# index.
band <- cut(cohort$industrialization_index, c(-Inf, 10, 20, 30, 40, Inf), right = FALSE,
           labels = c("<10", "10 to <20", "20 to <30", "30 to <40", "≥40"))
by_band <- do.call(rbind, lapply(levels(band), function(label) {
  d <- cohort[band == label, ]
  cbind(index_band = label, participants = nrow(d), communities = length(unique(d$community)),
        describe_measures(d, measures)[c("measure", "n", "q1", "median", "q3")])
}))
write.csv(by_band, file.path(out, "sample-by-industrialization.csv"), row.names = FALSE)

# For each Spearman correlation, use every participant in the H1 sample with both measures
# in that pair.
pairs <- combn(c("bmi", "body_fat", "fat_mass_kg"), 2, simplify = FALSE)
correlations <- do.call(rbind, lapply(pairs, function(pair) {
  d <- cohort[complete.cases(cohort[pair]), pair]
  data.frame(measure_1 = pair[1], measure_2 = pair[2], n = nrow(d),
             spearman = cor(d[[1]], d[[2]], method = "spearman"))
}))
write.csv(correlations, file.path(out, "adiposity-correlations.csv"), row.names = FALSE)

# Format a continuous measure as the median followed by its first and third quartiles.
median_iqr <- function(x, digits) {
  q <- quantile(x, c(0.5, 0.25, 0.75), na.rm = TRUE, names = FALSE)
  values <- formatC(q, digits = digits, format = "f")
  sprintf("%s [%s, %s]", values[1], values[2], values[3])
}

# Format a binary measure as a count and rounded percentage for Table 1.
count_percent <- function(v) sprintf("%d (%.0f%%)", sum(v), 100 * mean(v))

# H4 and H5 share the leptin sample, so Table 1 has four sample rows for the five
# hypotheses.
table1 <- do.call(rbind, lapply(1:4, function(h) {
  d <- samples[[h]]
  data.frame(Sample = c("Industrialization → knee OA (hypothesis 1)", "Industrialization → adiposity (hypothesis 2)",
                        "Adiposity → knee OA (hypothesis 3)", "Leptin subsample (hypotheses 4, 5)")[h],
    People = nrow(d), Communities = nlevels(d$community), Females = count_percent(d$sex == "female"),
    `Age, years` = median_iqr(d$age, 0), `Fat mass, kg` = median_iqr(d$fat_mass_kg, 1),
    `Radiographic knee OA` = count_percent(d$at_least1_knee_radio),
    `Symptomatic knee OA` = count_percent(d$at_least1_knee_sympto),
    `Leptin, ng/mL` = if (h == 4) median_iqr(d$leptin_ng_ml, 1) else "—",
    check.names = FALSE)
}))
write.csv(table1, file.path(out, "table-1.csv"), row.names = FALSE)
