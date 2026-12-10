# Example usage of OOB performance-weighted voting in OmicsBag

library(OmicsBag)

data("ExpressionData")

# Binary classification using shared bootstrap samples
result_both <- OmicsBag(
  data = ExpressionData,
  outcome = "label",
  bootstrap_replicates = 100,
  family = "binomial",
  selection_method = "CEP",
  aggregation = "both",
  plot = "none"
)
result_freq <- result_both$frequency
result_weighted <- result_both$oob

cat("Top 10 variables (frequency-based):\n")
print(head(result_freq$results[order(-result_freq$results$frequency), ], 10))

if (!is.null(result_weighted)) {
  cat("\nTop 10 variables (performance-weighted):\n")
  print(head(result_weighted$results[order(-result_weighted$results$score), ], 10))
  cat("\nWeight distribution summary:\n")
  print(summary(result_weighted$bootstrap$summary$oob_weight))

  hist(result_weighted$bootstrap$summary$oob_weight,
       main = "Distribution of OOB Performance Weights",
       xlab = "Weight",
       col = "lightblue",
       breaks = 20)
}

# Cox regression
result_cox <- OmicsBag(
  data = ExpressionData,
  outcome = c("time", "status"),
  bootstrap_replicates = 100,
  family = "cox",
  selection_method = "CEP",
  aggregation = "oob",
  plot = "none"
)

cat("\nTop 10 Cox features (", result_cox$settings$aggregation, "):\n", sep = "")
print(head(result_cox$results[order(-result_cox$results$score), ], 10))
