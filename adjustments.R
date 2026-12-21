# Derive the adjustment sets in SI Table S1.
args <- commandArgs(trailingOnly = TRUE)
if (length(args) > 1L) stop("Usage: Rscript adjustments.R [results-directory]")
out <- if (length(args)) args[1] else "results"
dir.create(out, recursive = TRUE, showWarnings = FALSE)

# Read the graph for all five hypotheses. Its node declarations give plotting positions,
# and each arrow states an assumed causal relationship.
graph <- dagitty::dagitty(paste(readLines("causal-model.dag"), collapse = "\n"))
exposures <- c("Industrialization", "Industrialization", "Adiposity", "Adiposity", "Leptin")
outcomes <- c("Knee OA", "Adiposity", "Knee OA", "Leptin", "Knee OA")

# Derive the minimal sufficient adjustment set for each total effect and collect the five
# sets for Table S1.
sets <- lapply(seq_along(exposures), function(i) {
  choices <- dagitty::adjustmentSets(graph, exposure = exposures[i], outcome = outcomes[i],
                                     effect = "total", type = "minimal")
  # H5 uses the set containing pregnancy, controlled by sample restriction.
  if (i == 5L) choices <- Filter(function(set) "Pregnancy" %in% set, choices)
  if (length(choices) != 1L) stop("The specified DAG did not identify one adjustment set for H", i)
  selected <- choices[[1]]
  data.frame(hypothesis = i, exposure = exposures[i], outcome = outcomes[i],
             adjustment_set = paste(sort(selected), collapse = ", "))
})
write.csv(do.call(rbind, sets), file.path(out, "adjustment-sets.csv"), row.names = FALSE)
