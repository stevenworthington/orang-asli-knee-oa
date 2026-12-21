# Generate a fictional cohort from specified distributions. No study records are read.
set.seed(731428)
n <- 488L
j <- 31L

# Assign fictional participants to communities of different sizes and give everyone in each
# community the same industrialization index.
community_levels <- sprintf("Simulated %02d", seq_len(j))
sizes <- 8L + as.integer(rmultinom(1L, n - 8L * j, runif(j, 0.7, 1.7)))
community <- rep(seq_len(j), sizes)
index <- sample(round(seq(4, 42, length.out = j) + runif(j, -0.4, 0.4), 2))
z <- (index[community] - 23) / 10

# Generate individual characteristics, using sex, age, and community industrialization to
# relate the measurements.
female <- rbinom(n, 1, 0.53)
age <- round(pmin(91, 40 + rgamma(n, shape = 1.45, scale = 9.0)), 2)
height <- round(rnorm(n, 159 - 9 * female - 0.045 * (age - 50), 5.5), 1)
lean <- pmax(25, 43 + 0.48 * (height - 153) - 3.8 * female + rnorm(n, 0, 4))
fat <- exp(2.22 + 0.52 * female + 0.14 * z + rnorm(n, 0, 0.53))
weight <- round(lean + fat, 1)
diet <- round(plogis(-0.50 * z + rnorm(n)), 3)
loading <- round(plogis(-0.40 * z + rnorm(n)), 3)
activity <- round(exp(3.72 - 0.10 * z - 0.012 * (age - 50) + rnorm(n, 0, 0.35)), 2)
leptin <- exp(6.95 + 0.055 * fat + 0.27 * female + rnorm(n, 0, 0.7))

# Draw radiographic OA with a community-specific baseline, then assign symptomatic OA among
# participants with radiographic OA.
community_intercept <- rnorm(j, 0, 0.32)
oa <- rbinom(n, 1, plogis(-1.24 + 0.048 * (age - 50) + 0.035 * (fat - 12) +
                             0.14 * z + community_intercept[community]))
symptomatic <- oa * rbinom(n, 1, plogis(0.12 + 0.013 * (age - 50)))

# Store one visit per fictional participant using the column names and units read by the analysis.
d <- data.frame(rid = sprintf("SIM-%04d", seq_len(n)), date = "2000-05-01",
                community = community_levels[community], industrialization_index = index[community],
                sex = ifelse(female == 1, "female", "male"), age = age, height_standing = height,
                weight = weight, body_fat = round(100 * fat / (fat + lean), 1),
                ad_mean_enmo_mg_0_24hr = activity, traditional_diet_score = diet,
                smoking = rbinom(n, 1, ifelse(female == 1, 0.13, 0.47)), subsistence_score = loading,
                pregnant_yn = ifelse(female == 1, 0L, NA_integer_),
                blood_draw_time = round(runif(n, 8.5, 16.5), 2), final_leptin_pg_ml = round(leptin, 1),
                at_least1_knee_radio = oa, at_least1_knee_sympto = symptomatic)

# Set pregnancy flags and missing measurements in separate groups so that the analysis
# scripts encounter different complete-case samples.
pregnant <- sample(which(female == 1 & age < 47), 4)
d$pregnant_yn[pregnant] <- 1L
eligible <- setdiff(seq_len(n), pregnant)
body_missing <- sample(eligible, 8)
d$body_fat[body_missing] <- NA
adjustment_missing <- sample(setdiff(eligible, body_missing), 35)
d$traditional_diet_score[adjustment_missing] <- NA
complete_adjustment <- setdiff(eligible, c(body_missing, adjustment_missing))
activity_missing <- sample(complete_adjustment, 77)
d$ad_mean_enmo_mg_0_24hr[activity_missing] <- NA
complete_activity <- setdiff(complete_adjustment, activity_missing)

# The assay subsample spans nine fictional communities, including the reference.
assay_communities <- c(2L, head(setdiff(order(sizes, decreasing = TRUE), 2L), 8L))
pool <- complete_activity[community[complete_activity] %in% assay_communities]

# Select one participant per assay community before sampling the rest of the 115-person
# leptin subsample.
first <- vapply(assay_communities, function(id) sample(pool[community[pool] == id], 1), integer(1))
assayed <- c(first, sample(setdiff(pool, first), 115L - length(first)))
d$final_leptin_pg_ml[-assayed] <- NA
d$blood_draw_time[-assayed] <- NA

# Add seven later visits with a missing height so that the example includes repeated
# observations.
repeat_visits <- d[sample(eligible, 7), ]
repeat_visits$date <- "2001-05-01"
repeat_visits$height_standing <- NA
write.csv(rbind(d, repeat_visits), "example-visits.csv", row.names = FALSE, na = "")
