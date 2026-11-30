# OmicsBag

OmicsBag selects features from single- and multi-omics data by aggregating regularized models across bootstrap samples. It returns a ranked feature table and a selected panel. Optional strategies incorporate omics block size, biological network evidence and out-of-bag (OOB) performance.

## Installation

Use R 4.3 or later. The following commands target the GitHub release and build the HTML tutorials:

```r
install.packages(c("BiocManager", "remotes", "knitr", "rmarkdown"))
BiocManager::install("SummarizedExperiment")
remotes::install_github("likelet/OmicsBag", ref = "v1.0.0", build_vignettes = TRUE)
```

Building the tutorials requires Pandoc. The main package includes the example CSVs. For automatic human network priors, download the matching companion archive from the [v1.0.0 release](https://github.com/likelet/OmicsBag/releases/tag/v1.0.0) and run the following from its download directory:

```r
install.packages("OmicsBagNetworkData_1.0.0.tar.gz", repos = NULL, type = "source")
```

## Example inputs

The package includes simulated measurements for 96 paired samples (48 in each response group). Both assay CSVs have features in rows and sample IDs in columns. The clinical CSV has one row per sample. Values and labels are synthetic. The tables preview the files used in the code below.

**RNA expression** · 16 features · [Download rna.csv](inst/extdata/toy/rna.csv)

| feature_id | S001 | S002 | S003 |
| --- | --- | --- | --- |
| TP53 | -1.302 | 2.53 | -0.375 |
| MYC | 0.616 | 0.954 | -1.558 |
| KRAS | 0.219 | -0.618 | 0.095 |

**Protein abundance** · 4 features · [Download protein.csv](inst/extdata/toy/protein.csv)

| feature_id | S001 | S002 | S003 |
| --- | --- | --- | --- |
| TP53 | -1.174 | -0.328 | -0.943 |
| EGFR | -0.781 | 0.833 | 0.528 |
| AKT1 | 0.437 | -0.535 | 0.899 |

**Clinical outcomes after recoding** · [Download clinical.csv](inst/extdata/toy/clinical.csv)

| sample_id | response |
| --- | --- |
| S001 | NR |
| S002 | R |
| S003 | NR |

## Select features from your own RNA matrix

Run the blocks in order. The example loads packaged CSVs and relabels their synthetic `case` and `control` groups as responder (`R`) and non-responder (`NR`). For your own data, set `example_dir` to the input directory and **omit the label translation** if your response column already contains `R` and `NR`. Use unique feature and sample identifiers and a numeric assay. Clinical rows are matched to assay columns by sample ID.

```r
library(OmicsBag)
example_dir <- system.file("extdata", "toy", package = "OmicsBag", mustWork = TRUE)

read_assay <- function(path) {
  as.matrix(read.csv(path, row.names = 1, check.names = FALSE))
}

rna <- read_assay(file.path(example_dir, "rna.csv"))
clinical <- read.csv(file.path(example_dir, "clinical.csv"), row.names = 1)

# Translate the two labels in the bundled synthetic file.
clinical$response <- unname(c(control = "NR", case = "R")[clinical$response])

make_se <- function(assay, clinical) {
  stopifnot(!anyDuplicated(colnames(assay)), all(colnames(assay) %in% rownames(clinical)))
  SummarizedExperiment::SummarizedExperiment(
    assays = list(expression = assay),
    colData = clinical[colnames(assay), , drop = FALSE]
  )
}

se <- make_se(rna, clinical)

single <- OmicsBag(
  se, outcome = "response", family = "binomial",
  positive_class = "R", bootstrap_replicates = 20, seed = 1
)
omicsbag_selected_features(single)
```

The reference run for these measurements selected `TP53`, `MYC` and `JAK1` (R 4.5.0, glmnet 4.1-10). The small bootstrap count keeps the tutorial quick. The software default is 1,000.

## Configure the learner

The default learner uses LASSO (`alpha = 1`) and selects `lambda.min` by four-fold internal cross-validation. For Elastic Net, choose a fixed alpha between zero and one. The example uses five inner folds and the largest lambda within one standard error of the minimum cross-validation error. Alpha controls the L1/L2 penalty mixture. Feature and block priors control relative penalties across features.

```r
en <- OmicsBag(
  se, outcome = "response", family = "binomial", positive_class = "R",
  learner = omicsbag_glmnet(alpha = 0.5, lambda_type = "lambda.1se"),
  nfolds = 5, bootstrap_replicates = 20, seed = 1
)
omicsbag_selected_features(en)
```

## Combine RNA and protein with a size prior

Read the protein file and reuse the RNA and clinical data above. The block names in `list(RNA = ..., PROTEIN = ...)` supply the prefixes. Keep the original row names in the CSV files. The two TP53 measurements then have distinct IDs, `RNA::TP53` and `PROTEIN::TP53`.

`integrate_omics_data()` accepts samples in rows, so transpose each assay on input. Here `sample_policy = "error"` requires matching sample sets. Transpose the integrated matrix back to features in rows for `SummarizedExperiment`.

```r
protein <- read_assay(file.path(example_dir, "protein.csv"))
blocks <- integrate_omics_data(
  list(RNA = t(rna), PROTEIN = t(protein)),
  prefix_sep = "::", sample_policy = "error"
)
multi <- OmicsBag(
  make_se(t(blocks$matrix), clinical), outcome = "response", family = "binomial",
  positive_class = "R", omics_groups = blocks$omics_groups,
  size_prior = "stabilized", bootstrap_replicates = 20, seed = 1
)
multi$settings$size_prior_block_weights
```

The stabilized prior uses the number of candidate features in each block. In this example it gives the smaller protein block a higher prior weight. To fit the same integrated data with ordinary penalties, use `size_prior = "none"`.

| Block | Candidate features | Prior weight |
| --- | ---: | ---: |
| RNA | 16 | 0.9167 |
| PROTEIN | 4 | 1.0833 |

## Inspect and export the result

```r
head(multi$results[, c("feature", "frequency", "score")])
selected <- omicsbag_selected_features(multi)
writeLines(selected, "selected_features.txt")
```

The first six rows of the ranked table from the example are shown below. With the default frequency aggregation, `frequency` counts bootstrap fits selecting the feature and `score` equals that count. The table is a ranking; the selection rule determines the final panel.

| feature | frequency | score |
| --- | ---: | ---: |
| RNA::TP53 | 20 | 20 |
| RNA::MYC | 20 | 20 |
| PROTEIN::TP53 | 20 | 20 |
| PROTEIN::EGFR | 20 | 20 |
| PROTEIN::AKT1 | 16 | 16 |
| RNA::STAT3 | 12 | 12 |

The exported `selected_features.txt` contains the 11 selected IDs, one per line:

```text
RNA::TP53
RNA::MYC
PROTEIN::TP53
PROTEIN::EGFR
PROTEIN::AKT1
RNA::STAT3
RNA::PIK3CA
RNA::AKT1
RNA::SMAD4
RNA::PTEN
RNA::JAK1
```

## Network prior

With the companion installed, check coverage on the same feature universe you will fit. RNA uses STRING and Reactome.

```r
pre <- network_preflight(rownames(rna), omics_type = "RNA", network_mode = "auto")
pre$source_summary[, c("source", "coverage", "status", "effective_weight")]

net <- OmicsBag(
  se, outcome = "response", family = "binomial", positive_class = "R",
  network_prior = "auto", omics_type = "RNA",
  bootstrap_replicates = 20, seed = 1
)
omicsbag_selected_features(net)
```

For your own evidence table, use the [custom-source example](vignettes/network-priors.Rmd#custom-feature-scores). It runs using only the main package.

## OOB aggregation

The two rankings use the same bootstrap fits. Frequency counts selections. OOB aggregation weights each fit’s vote by its performance on samples left out of that draw. Choose `"raw"`, `"rank"` or `"shrink"` through `oob_weight_strategy`. OOB requires sampling with replacement, a fixed alpha and ungrouped inner folds. If all weights are zero, the package warns and returns the frequency result. In a combined fit, `both$oob` is then `NULL`. The per-draw AUC used here is a voting input. Estimate the predictive performance of a selected panel on held-out samples, repeating feature selection within each training split.

```r
both <- OmicsBag(
  se, outcome = "response", family = "binomial", positive_class = "R",
  aggregation = "both", oob_score_metric = "auc", oob_weight_strategy = "rank",
  bootstrap_replicates = 20, seed = 1
)
omicsbag_selected_features(both$frequency)
if (!is.null(both$oob)) {
  print(head(both$oob$results[, c("feature", "frequency", "score")]))
  print(omicsbag_selected_features(both$oob))
}
```

## Choose a panel rule

| Rule | How the panel is selected | What to inspect |
| --- | --- | --- |
| CEP (default) | Finds an elbow in the ranked score curve. | Effective method and fallback reason if no elbow is retained. |
| PST | Tests selection counts against a shared binomial null under frequency aggregation. | `pst_p_value` and `pst_p_adjust` in the result table. |
| PERT | Repeats selection after permuting outcomes. Uses frequency aggregation. | Empirical `p_value` and adjusted `p_adjust` in the result table. |

The first RNA example uses CEP. To apply PST or PERT to the same inputs:

```r
pst <- OmicsBag(
  se, outcome = "response", family = "binomial", positive_class = "R",
  selection_method = "PST", bootstrap_replicates = 20, seed = 1
)
head(pst$results[, c("feature", "pst_p_value", "pst_p_adjust")])

pert <- OmicsBag(
  se, outcome = "response", family = "binomial", positive_class = "R",
  selection_method = "PERT", aggregation = "frequency",
  bootstrap_replicates = 20, permutation_replicates = 100, seed = 1
)
omicsbag_selected_features(pert)
```

For an empty panel, inspect `single$status$inference`, `single$settings$selection_method_effective` and `single$settings$cutoff_fallback_reason`. For a combined fit, inspect these fields on the relevant branch. To take a fixed number of candidates, use `head(single$results$feature, 10)` for the first ten available rows of the ranking.

OmicsBag uses the first assay in a `SummarizedExperiment` and calls `as.matrix()`. A sparse or delayed input can therefore require memory for a dense matrix.

## Tutorials

- [Getting started with OmicsBag](vignettes/OmicsBag.Rmd) follows a response analysis from CSV import through panel selection, model configuration and paired comparisons.
- [Network priors and feature mapping](vignettes/network-priors.Rmd) walks through automatic, manual and custom priors, source coverage, identifier mapping and local snapshot formats.

To open the rendered HTML in R after installing with vignettes:

```r
vignette("OmicsBag", package = "OmicsBag")
vignette("network-priors", package = "OmicsBag")
```
