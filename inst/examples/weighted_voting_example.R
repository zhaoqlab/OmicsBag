# Example usage of OOB performance-weighted voting in OmicsBag

library(OmicsBag)

# Load example data
data("ExpressionData")

# Example 1: Binary classification with shared Frequency/OOB bootstrap bags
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

# Compare results
cat("Top 10 variables (frequency-based):\n")
print(head(result_freq$results[order(-result_freq$results$frequency), ], 10))

cat("\nTop 10 variables (performance-weighted):\n")
print(head(result_weighted$results[order(-result_weighted$results$score), ], 10))

# Examine weight distribution
if (!is.null(result_weighted$bootstrap$summary$oob_weight)) {
  cat("\nWeight distribution summary:\n")
  print(summary(result_weighted$bootstrap$summary$oob_weight))

  # Plot weight distribution
  hist(result_weighted$bootstrap$summary$oob_weight,
       main = "Distribution of OOB Performance Weights",
       xlab = "Weight",
       col = "lightblue",
       breaks = 20)
}

# Example 3: Cox regression with performance-weighted method
result_cox <- OmicsBag(
  data = ExpressionData,
  outcome = c("time", "status"),
  bootstrap_replicates = 100,
  family = "cox",
  selection_method = "CEP",
  aggregation = "oob",
  plot = "none"
)

cat("\nTop 10 variables (Cox, performance-weighted):\n")
print(head(result_cox$results[order(-result_cox$results$score), ], 10))
