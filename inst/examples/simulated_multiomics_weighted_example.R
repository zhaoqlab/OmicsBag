# Simulated multi-omics test for OmicsBag
#
# Purpose:
# - Verify Elastic Net alpha, OOB performance voting, and omics-level weights.
# - Keep dimensions modest so this can be used as a smoke test.

suppressPackageStartupMessages({
  library(SummarizedExperiment)
  library(OmicsBag)
})

set.seed(1005)

n <- 120
omics_sizes <- c(RNA = 80, METH = 60, miRNA = 40)
feature_groups <- rep(names(omics_sizes), omics_sizes)
feature_names <- unlist(Map(function(group, size) {
  sprintf("%s_%03d", group, seq_len(size))
}, names(omics_sizes), omics_sizes), use.names = FALSE)

x <- matrix(rnorm(length(feature_names) * n), nrow = length(feature_names))
rownames(x) <- feature_names
colnames(x) <- sprintf("sample_%03d", seq_len(n))

# Correlated signal blocks across omics.
latent <- rnorm(n)
rna_idx <- which(feature_groups == "RNA")[1:5]
meth_idx <- which(feature_groups == "METH")[1:4]
mirna_idx <- which(feature_groups == "miRNA")[1:3]
x[rna_idx, ] <- sweep(x[rna_idx, ], 2, latent, "+")
x[meth_idx, ] <- sweep(x[meth_idx, ], 2, 0.8 * latent, "-")
x[mirna_idx, ] <- sweep(x[mirna_idx, ], 2, 0.5 * latent, "+")

eta <- 1.3 * x["RNA_001", ] - 1.0 * x["METH_001", ] + 0.8 * x["miRNA_001", ]
prob <- 1 / (1 + exp(-eta))
y <- rbinom(n, size = 1, prob = prob)

se <- SummarizedExperiment(
  assays = list(counts = x),
  colData = data.frame(y = y, row.names = colnames(x))
)

omics_groups <- setNames(feature_groups, feature_names)

fit_equal <- OmicsBag(
  data = se,
  outcome = "y",
  bootstrap_replicates = 40,
  family = "binomial",
  selection_method = "PST",
  learner = omicsbag_glmnet(alpha = 0.5),
  aggregation = "frequency",
  size_prior = "custom",
  omics_groups = omics_groups,
  omics_weights = c(RNA = 1, METH = 1, miRNA = 1),
  filter_method = "none",
  plot = "none",
  nfolds = 4
)

fit_weighted <- OmicsBag(
  data = se,
  outcome = "y",
  bootstrap_replicates = 40,
  family = "binomial",
  selection_method = "PST",
  learner = omicsbag_glmnet(alpha = 0.5),
  aggregation = "oob",
  size_prior = "custom",
  omics_groups = omics_groups,
  omics_weights = c(RNA = 1.2, METH = 1.0, miRNA = 0.8),
  filter_method = "none",
  plot = "none",
  nfolds = 4
)

print(head(fit_equal$results, 10))
print(head(fit_weighted$results, 10))
print(summary(fit_weighted$bootstrap$summary$oob_weight))
