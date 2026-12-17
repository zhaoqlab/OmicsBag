# OmicsBag

**English** | [简体中文](https://github.com/zhaoqlab/OmicsBag/blob/main/README.zh-CN.md)

[![Release](https://img.shields.io/github/v/release/zhaoqlab/OmicsBag?include_prereleases)](https://github.com/zhaoqlab/OmicsBag/releases)
[![R](https://img.shields.io/badge/R-%E2%89%A5%204.3-276DC3?logo=r&logoColor=white)](https://www.r-project.org/)

OmicsBag selects features from single- and multi-omics data by aggregating regularized models across bootstrap samples. It returns a ranked feature table and a selected panel. Optional strategies incorporate omics block size, biological network evidence and out-of-bag (OOB) performance.

[Tutorials](#tutorials) · [Installation](#installation) · [Basic usage](#1-basic-usage-by-outcome) · [Optional modules](#2-optional-modules) · [Cutoffs](#3-feature-selection-cutoffs) · [Releases](https://github.com/zhaoqlab/OmicsBag/releases)

**Citation.** To cite the installed version of OmicsBag, run `citation("OmicsBag")` in R. For BibTeX, use `toBibtex(citation("OmicsBag"))`.

**Issues.** For installation problems or unexpected results, include your OmicsBag version, a minimal reproducible example and the output of `sessionInfo()` in a [GitHub issue](https://github.com/zhaoqlab/OmicsBag/issues).

## Tutorials

- [Getting started with OmicsBag](vignettes/OmicsBag.Rmd) follows a response analysis from CSV import through panel selection, model configuration and paired comparisons.
- [Network priors and feature mapping](vignettes/network-priors.Rmd) walks through automatic, manual and custom priors, source coverage, identifier mapping and local snapshot formats.

After [installing the package with vignettes](#installation), open the rendered HTML tutorials in R:

```r
vignette("OmicsBag", package = "OmicsBag")
vignette("network-priors", package = "OmicsBag")
```

| Tutorial | Sections |
| --- | --- |
| Basic usage | [Input data](#prepare-the-input-data) · [Binary](#binary-classification) · [Continuous](#continuous-outcome) · [Survival](#cox-survival-analysis) · [Learner](#configure-the-learner) |
| Optional modules | [Multi-omics integration and size prior](#21-multi-omics-integration-and-size-prior) · [Network priors](#22-network-priors) · [OOB aggregation](#23-oob-aggregation) |
| Panel selection | [CEP, PST and PERT](#3-feature-selection-cutoffs) |
| Advanced reference | [Identifier mapping and custom sources](#4-advanced-network-configuration) · [Reproducibility](#5-reproducibility) |

## Installation

Use R 4.3 or later. The following commands install the current GitHub main branch and build the HTML tutorials:

```r
install.packages(c("BiocManager", "remotes", "knitr", "rmarkdown"))
BiocManager::install("SummarizedExperiment")
remotes::install_github("zhaoqlab/OmicsBag", ref = "main", build_vignettes = TRUE,
                        dependencies = NA)
```

For reproducible analyses, replace `main` with the exact commit SHA used in the study. The existing `v1.0.0` tag refers to the original release.

Building the tutorials requires Pandoc. The main package includes the example CSVs. The optional network-data package is installed separately in [Network priors](#22-network-priors).

## Recommended workflow

For a first analysis, run the [binary classification example](#binary-classification) and inspect its ranked features and selected panel. Use the branches below when your study has paired assays, external biological evidence or a reason to weight bootstrap votes by predictive performance.

```mermaid
%%{init: {"htmlLabels": false, "flowchart": {"padding": 25, "wrappingWidth": 260, "nodeSpacing": 40, "rankSpacing": 50}}}%%
flowchart TD
    A["Single omics"] --> C["Sample alignment"]
    B["Paired multi-omics"] --> D["Block alignment"]
    D --> E["Prefix feature IDs"]

    C --> F["Model input"]
    E --> F

    E --> G["Optional omics-size prior"]
    F --> H["Optional network prior"]

    G --> I["Prior integration and penalty factors"]
    H --> I

    F --> J["Bootstrap learner fitting"]
    I --> J
    K["LASSO / Elastic Net"] --> J

    J --> L["Selection frequency"]
    J --> M["OOB weighting"]

    L --> N["CEP / PST / PERT"]
    M --> O["CEP / PST"]

    N --> P["Feature ranking and selected panel"]
    O --> P
```

## 1. Basic usage by outcome

### Example inputs

The example represents a synthetic solid-tumor treatment cohort of 96 patients (48 responders and 48 non-responders). Paired pretreatment RNA and protein measurements serve as candidate predictors. Both assay CSVs have features in rows and sample IDs in columns. The clinical CSV has one row per patient and includes imaging-based response at the first assessment (month 2), percentage change in target-lesion size, and progression-free survival (PFS) from treatment initiation. All measurements and outcomes are simulated for illustration. The tables preview the files used below.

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

**Clinical outcomes** · [Download clinical.csv](inst/extdata/toy/clinical.csv)

| sample_id | response | tumor_change_pct | pfs_time | pfs_status |
| --- | --- | ---: | ---: | ---: |
| S001 | NR | -2.9 | 4.025 | 1 |
| S002 | R | -47.4 | 23.879 | 0 |
| S003 | NR | 34.6 | 2.000 | 1 |
| S004 | R | -71.7 | 15.535 | 0 |

| Field | Definition |
| --- | --- |
| `sample_id` | Unique patient/sample identifier |
| `response` | R = responder (partial response); NR = non-responder (stable or progressive disease) at the first assessment |
| `tumor_change_pct` | Percentage change in the sum of target-lesion diameters from baseline to month 2; negative values indicate shrinkage |
| `pfs_time` | Months from treatment initiation to progression, death or last progression-free follow-up |
| `pfs_status` | 1 = progression or death; 0 = no event observed by the last follow-up (right-censored) |

### Prepare the input data

**Packaged example.** Run the setup below, then choose the binary, continuous or Cox example.

**Your own data.** Prepare comma-separated files (CSV) with column headers, following the example tables above. A single-omics analysis needs one assay file and one clinical file. For a joint analysis, prepare one file per assay.

| File | First column | Remaining columns |
| --- | --- | --- |
| RNA or protein | One row per feature, identified by an ID unique within the assay | One column per sample, headed by a unique sample ID. Cells contain finite numeric measurements after preprocessing. Keep additional feature annotations in a separate table. |
| Clinical | One row per sample, identified by the exact ID used in the assay headers | One column per clinical variable. Include the outcome columns needed for your analysis and complete outcome values for the samples used in the fit. |

**What to replace.** Replace the entire `example_dir <- system.file(...)` line below with `example_dir <- "data/my_study"`, then edit the filenames. This relative path starts at the current R working directory (`getwd()`). You can ignore `protein_file` for a single RNA assay. In the `OmicsBag()` call for your chosen outcome, replace the arguments as follows.

| Analysis | Example clinical columns | Arguments in the model call |
| --- | --- | --- |
| Binary | `response` contains `R` and `NR` | `outcome = "response", positive_class = "R"`. Supply the column name and the actual label of the positive class. |
| Continuous | `tumor_change_pct` contains numeric values | `outcome = "tumor_change_pct", family = "gaussian"` |
| Cox survival | `pfs_time` records follow-up time. In `pfs_status`, 1 denotes an event and 0 denotes censoring. | `outcome = c("pfs_time", "pfs_status"), family = "cox", cox_event = 1`. Give time first and status second. For an event label of `"died"`, use `cox_event = "died"`. |

```r
library(OmicsBag)
example_dir <- system.file("extdata", "toy", package = "OmicsBag", mustWork = TRUE)
rna_file <- "rna.csv"
clinical_file <- "clinical.csv"
protein_file <- "protein.csv"

read_assay <- function(path) {
  as.matrix(read.csv(path, row.names = 1, check.names = FALSE))
}

rna <- read_assay(file.path(example_dir, rna_file))
clinical <- read.csv(file.path(example_dir, clinical_file), row.names = 1, check.names = FALSE)

make_se <- function(assay, clinical) {
  stopifnot(is.numeric(assay), all(is.finite(assay)),
            !is.null(rownames(assay)), !anyDuplicated(rownames(assay)),
            !is.null(colnames(assay)), !anyDuplicated(colnames(assay)),
            all(colnames(assay) %in% rownames(clinical)))
  SummarizedExperiment::SummarizedExperiment(
    assays = list(expression = assay),
    colData = clinical[colnames(assay), , drop = FALSE]
  )
}

se <- make_se(rna, clinical)
```

For a joint-only analysis, skip the last line if the RNA-only samples do not all have clinical records; construct `se_multi` after matching assays and clinical outcomes in Section 2.1.

OmicsBag uses the first assay in a `SummarizedExperiment` and calls `as.matrix()`. A sparse or delayed input can therefore require memory for a dense matrix. Perform platform-appropriate normalization, transformation, quality control and missing-value handling before fitting. For predictive evaluation, learn data-dependent preprocessing and feature selection within each training split.

All `OmicsBag()` fits display bootstrap progress by default. Parallel fits report each worker’s completed fits. Permutation analyses also report valid and attempted permutations. Set `verbose = FALSE` to silence progress for batch runs.

### Binary classification

The response column has two classes. Specify `positive_class` explicitly for labels other than 0/1 or FALSE/TRUE. The default aggregation is frequency, and the default panel rule is CEP.

```r
single <- OmicsBag(
  se, outcome = "response", family = "binomial",
  positive_class = "R", bootstrap_replicates = 20, seed = 1
)
omicsbag_selected_features(single)
```

The reference run for these measurements selected `TP53`, `MYC` and `JAK1` (R 4.5.0, glmnet 4.1-10). The small bootstrap count keeps the tutorial quick. The software default is 1,000.

For the ranked table, use `head(single$results[, c("feature", "frequency", "score")])`. For the selected panel, use `omicsbag_selected_features(single)`. Export either result as needed:

```r
write.csv(single$results, "rna_feature_ranking.csv", row.names = FALSE)
writeLines(omicsbag_selected_features(single), "rna_selected_features.txt")
```

### Continuous outcome

To identify pretreatment molecular features associated with the magnitude of tumor-size change, set `family = "gaussian"` and use the numeric `tumor_change_pct` column already loaded during setup. Reuse `se`.

```r
continuous <- OmicsBag(
  se, outcome = "tumor_change_pct", family = "gaussian",
  bootstrap_replicates = 20, seed = 1
)
head(continuous$results[, c("feature", "frequency", "score")])
omicsbag_selected_features(continuous)
```

With 20 bootstrap replicates and `seed = 1`, the reference run selected
`TP53` and `MYC`. This result is illustrative and can change with the seed,
bootstrap count, learner settings or software versions.

### Cox survival analysis

To select pretreatment molecular features associated with PFS, set `family = "cox"` and provide `pfs_time` and `pfs_status` in that order. The time unit is months; `pfs_status = 1` denotes progression or death and `pfs_status = 0` indicates that no event was observed by the last follow-up (right-censored).

```r
survival_fit <- OmicsBag(
  se, outcome = c("pfs_time", "pfs_status"), family = "cox", cox_event = 1,
  bootstrap_replicates = 20, seed = 1
)
head(survival_fit$results[, c("feature", "frequency", "score")])
omicsbag_selected_features(survival_fit)
```

With 20 bootstrap replicates and `seed = 1`, the reference run selected
`MYC`. Cox results should be reproduced with the same R and `glmnet` versions,
because tie-handling capabilities can differ between dependency versions.
The glmnet learner requests Efron by default; glmnet 4.1-10 uses Breslow
regardless of that request and emits a compatibility warning for Efron.
Versions exposing `cox.ties` use the requested method. Check
`survival_fit$settings$glmnet_cox_ties_requested` and
`survival_fit$settings$glmnet_cox_ties_effective` to distinguish the two.
The optional Cox pre-filter uses `filter_cox_ties` independently.

For your own data, specify the follow-up time and event-status columns, in that order, through `outcome`. Set `cox_event` to the value in the status column that denotes an observed event, not the column name. For example, use `cox_event = 1` for 0/1 coding, `cox_event = "event"` for "censored"/"event", or `cox_event = "died"` for "alive"/"died" in an overall survival analysis. OmicsBag encodes the specified label as 1 (event) and the other status as 0 (no observed event). Use a consistent time unit and handle missing values in the selected outcome before fitting. Pass the same event label to the input check, for example `omicsbag_preflight(se, c("os_time", "os_status"), family = "cox", cox_event = "died")`.

**Event counts in Cox analyses.** The input check requires at least two observed events in the analysis cohort. The default learner stratifies inner cross-validation by event status among the patients in each bootstrap draw. When both events and censored observations are present, three-fold CV requires at least three distinct in-bag patients per group. If OOB weighting is enabled, Cox scoring also requires at least five events among the patients left out of that draw by default (`oob_min_event = 5`).

**Troubleshooting:** If convergence warnings occur during Cox model fitting, we recommend using `glmnet` ≥ 5.2, which includes a numerical correction for Efron's method of handling tied event times. Alternatively, specify the Breslow approximation using `learner = omicsbag_glmnet(cox_ties = "breslow")`.

### Configure the learner

The default learner uses LASSO (`alpha = 1`) and selects `lambda.min` by four-fold internal cross-validation. For Elastic Net, choose a fixed alpha between zero and one. The example uses five inner folds and the largest lambda within one standard error of the minimum cross-validation error. Alpha controls the L1/L2 penalty mixture. Feature and block priors control relative penalties across features.

```r
en <- OmicsBag(
  se, outcome = "response", family = "binomial", positive_class = "R",
  learner = omicsbag_glmnet(alpha = 0.5, lambda_type = "lambda.1se"),
  nfolds = 5, bootstrap_replicates = 20, seed = 1
)
omicsbag_selected_features(en)
```

To select the Elastic Net alpha automatically, specify candidate values through `alpha_grid` directly in `omicsbag_glmnet()`. The setting `alpha_selection = "cv.min"` selects alpha based on cross-validation error on the training data. The selected alpha is then used for the bootstrap fits:

```r
en_auto <- OmicsBag(
  se, outcome = "response", family = "binomial", positive_class = "R",
  learner = omicsbag_glmnet(
    alpha_grid = c(0.2, 0.4, 0.6, 0.8),
    alpha_selection = "cv.min", lambda_type = "lambda.min"
  ),
  nfolds = 5, bootstrap_replicates = 20, seed = 1
)
omicsbag_selected_features(en_auto)
```

## 2. Optional modules

Each module can be enabled separately. The examples reuse the prepared binary RNA data unless an integrated assay is specified.

### 2.1 Multi-omics integration and size prior

#### Sample matching and preprocessing

Joint analysis uses a single sample-by-feature matrix; each retained sample must have measurements in every included omics block. You do **not** need to manually subset assays to paired samples if you use the default intersection policy. You do need to use consistent sample IDs across assays and clinical metadata, and ensure that each input assay is a non-empty finite numeric matrix with unique sample and feature IDs. Assays are validated before matching, so missing values in even a subsequently dropped sample must be handled before integration.

| `sample_policy` | Behavior when assays contain different sample sets |
| --- | --- |
| `"intersect"` (default) | Retains only IDs present in every assay, in the order of the first assay; warns when samples are dropped. Errors if no sample is shared. |
| `"error"` | Requires identical sample-ID sets; aligns differing row orders automatically. Errors if any sample is absent from any assay. |

For example, if RNA has 100 samples, protein has 80, and 70 IDs overlap, the default integrates 70 samples, discarding 30 RNA-only and 10 protein-only samples. The function does not retain the union, impute an absent assay or pair samples by row position. Review the retained cohort for sample loss, class imbalance and potential selection bias. If complete-case integration is unsuitable, consider separate single-omics analyses or an explicitly designed missing-modality method.

#### Define omics block names and integrate assays

Define block names directly in the `list()` passed to `integrate_omics_data()`. In `list(RNA = t(rna), PROTEIN = t(protein))`, `RNA` and `PROTEIN` on the left of `=` are user-defined names; the expressions on the right are the corresponding numeric matrices (transpose the original feature-by-sample CSV matrices using `t()`). These names are not fixed software options and can be changed to `transcriptome`, `protein_panel`, or other names. Block names must be unique and non-empty. Neither block names nor original feature IDs may contain `prefix_sep` (default: `::`).

The function prefixes feature IDs with their block names and returns the block assignment for each feature in `blocks$omics_groups`. For example:

| Name in `list()` | Original feature | Integrated feature ID |
| --- | --- | --- |
| `RNA` | TP53 | `RNA::TP53` |
| `PROTEIN` | TP53 | `PROTEIN::TP53` |
| `transcriptome` | TP53 | `transcriptome::TP53` |

The following examples consistently use `RNA` and `PROTEIN`. To add a third paired assay, include another named matrix in the list, such as `METHYLATION = t(meth)` (assuming `meth` has been loaded).

To use custom block names, set them directly in the named list:

```r
protein <- read_assay(file.path(example_dir, protein_file))
named_blocks <- integrate_omics_data(
  list(
    transcriptome = t(rna),
    protein_panel = t(protein)
  ),
  sample_policy = "intersect", prefix_sep = "::"
)

head(named_blocks$omics_groups)
```

This creates feature IDs such as `transcriptome::TP53` and
`protein_panel::TP53`. For a network prior, map these names to canonical
types with `omics_type = c(transcriptome = "RNA", protein_panel = "PROTEIN")`.
For custom size weights, use the same names, for example
`omics_weights = c(transcriptome = 1, protein_panel = 1.5)`.

```r
protein <- read_assay(file.path(example_dir, protein_file))

# Inspect overlap before integrating (input CSVs have samples in columns).
shared <- intersect(colnames(rna), colnames(protein))
length(shared)
setdiff(colnames(rna), shared)
setdiff(colnames(protein), shared)

# Default: align and keep common samples, even when sample sets differ.
blocks <- integrate_omics_data(
  list(RNA = t(rna), PROTEIN = t(protein)),
  sample_policy = "intersect", prefix_sep = "::"
)
blocks$sample_report
blocks$sample_ids
head(blocks$feature_map)

# Clinical matching is separate; every retained sample needs an outcome.
stopifnot(all(blocks$sample_ids %in% rownames(clinical)))
se_multi <- make_se(t(blocks$matrix), clinical)
```

#### Optional: preselect paired samples and require exact matching

To explicitly define the analysis cohort, first determine the shared assay and clinical IDs, remove samples missing the selected outcome, subset the assays, and then require matching sets. The following binary-outcome example uses the same block names as above:

```r
paired <- Reduce(intersect, list(colnames(rna), colnames(protein),
                                rownames(clinical)))
paired <- paired[!is.na(clinical[paired, "response"])]
stopifnot(length(paired) > 0)
blocks_strict <- integrate_omics_data(
  list(RNA = t(rna[, paired, drop = FALSE]),
       PROTEIN = t(protein[, paired, drop = FALSE])),
  sample_policy = "error", prefix_sep = "::"
)
se_multi_strict <- make_se(t(blocks_strict$matrix), clinical)
```

`integrate_omics_data()` aligns samples and prefixes feature IDs; it does not perform assay normalization, batch correction, feature filtering or imputation. For more than two blocks, the intersection is calculated across every block. Input assays have samples in rows; the integrated matrix is transposed for `SummarizedExperiment`, which requires features in rows.

#### Joint analysis without size correction

```r
multi_baseline <- OmicsBag(
  se_multi, outcome = "response", family = "binomial", positive_class = "R",
  omics_groups = blocks$omics_groups, size_prior = "none",
  bootstrap_replicates = 20, seed = 1
)
omicsbag_selected_features(multi_baseline)
```

#### Joint analysis with an omics-size prior

By default, `size_prior = "none"` disables omics-block size correction. Set `size_prior = "stabilized"` to adjust relative feature penalization according to the number of eligible features in each omics block. The correction strength is controlled by `size_gamma`, which ranges from 0 to 1 (default: 0.25). A value of 0 disables size correction.

```r
multi <- OmicsBag(
  se_multi, outcome = "response", family = "binomial", positive_class = "R",
  omics_groups = blocks$omics_groups, size_prior = "stabilized", size_gamma = 0.25,
  bootstrap_replicates = 20, seed = 1
)

multi$settings$size_prior_block_weights
```

In this example, the smaller protein block receives a higher prior weight.

| Omics block | Candidate features | Prior weight |
|---|---:|---:|
| RNA | 16 | 0.9167 |
| PROTEIN | 4 | 1.0833 |

Higher prior weights correspond to lower relative penalties, thereby modulating feature competition across omics blocks.

#### Comparing results before and after size correction

Compare feature selection frequencies before and after applying the omics-size prior:

```r
comparison <- merge(
  multi_baseline$results[, c("feature", "frequency")],
  multi$results[, c("feature", "frequency")],
  by = "feature", all = TRUE,
  suffixes = c("_baseline", "_prior")
)

comparison$frequency_baseline[is.na(comparison$frequency_baseline)] <- 0
comparison$frequency_prior[is.na(comparison$frequency_prior)] <- 0

comparison$delta_frequency <-
  comparison$frequency_prior - comparison$frequency_baseline

comparison[order(-comparison$delta_frequency), ]
```

The following table illustrates changes in selection frequency for representative features.

| Feature | Baseline | Size prior | Difference |
|---|---:|---:|---:|
| PROTEIN::AKT1 | 13 | 16 | +3 |
| PROTEIN::MAPK1 | 2 | 4 | +2 |
| PROTEIN::TP53 | 20 | 20 | 0 |
| PROTEIN::EGFR | 20 | 20 | 0 |
| RNA::AKT1 | 13 | 11 | −2 |
| RNA::BRAF | 6 | 4 | −2 |

In this example, the omics-size prior increased the selection frequencies of several protein features while maintaining a comparable mean bootstrap model size (9.45 vs. 9.20). These changes illustrate how the size prior modulates feature competition across omics blocks.

#### Inspecting and exporting results

Inspect the consensus feature ranking and extract the final set of selected features:

```r
head(multi$results[, c("feature", "frequency", "score")])

selected <- omicsbag_selected_features(multi)
selected
```

The following table shows the first six rows of the ranked results. Under the default Frequency aggregation, `frequency` represents the number of bootstrap fits in which a feature was selected, and `score` equals this selection frequency.

| Feature | Frequency | Score |
|---|---:|---:|
| RNA::TP53 | 20 | 20 |
| RNA::MYC | 20 | 20 |
| PROTEIN::TP53 | 20 | 20 |
| PROTEIN::EGFR | 20 | 20 |
| PROTEIN::AKT1 | 16 | 16 |
| RNA::STAT3 | 12 | 12 |

In this example, the default CEP rule selected four features without size correction and eleven features after applying the omics-size prior. The final feature set is determined by the consensus ranking and the corresponding cutoff.

Export the selected features and the complete ranking:

```r
writeLines(selected, "selected_features.txt")

write.csv(
  multi$results, "feature_ranking.csv",
  row.names = FALSE
)
```

The `selected_features.txt` file contains the selected feature IDs, one per line. The `feature_ranking.csv` file contains the complete ranking of returned candidate features and the associated selection information.

#### Custom omics-size prior weights

In addition to calculating weights from omics-block sizes, users can manually specify relative block weights by setting `size_prior = "custom"`.

The names in `omics_weights` must match the omics-block names defined during data integration, and each block must be assigned a positive weight. The following example assigns relative weights of 1 and 1.5 to RNA and PROTEIN, respectively.

```r
custom_size <- OmicsBag(
  se_multi, outcome = "response", family = "binomial", positive_class = "R",
  omics_groups = blocks$omics_groups,
  size_prior = "custom", omics_weights = c(RNA = 1, PROTEIN = 1.5),
  bootstrap_replicates = 20, seed = 1
)

custom_size$settings$size_prior_block_weights
omicsbag_selected_features(custom_size)
```

Custom block weights allow users to incorporate research objectives, omics data quality, or prior biological knowledge into the feature selection process.

### 2.2 Network priors

#### Install the companion data package

The main OmicsBag package is sufficient for basic analysis, size correction and OOB weighting. For automatic human network priors, download `OmicsBagNetworkData_1.0.0.tar.gz` from the [v1.0.0 release](https://github.com/zhaoqlab/OmicsBag/releases/tag/v1.0.0) and install it using the full local path to the downloaded archive (replace the example path with your actual path):

```r
install.packages(
  "/the/path/to/package/OmicsBagNetworkData_1.0.0.tar.gz",
  repos = NULL, type = "source"
)
packageVersion("OmicsBagNetworkData")
```

Alternatively, install directly from the GitHub Release asset URL without manually downloading the archive. The data package is large, so the example increases the download timeout. Choose either local or remote installation.

```r
options(timeout = max(1200, getOption("timeout")))
remotes::install_url(
  "https://github.com/zhaoqlab/OmicsBag/releases/download/v1.0.0/OmicsBagNetworkData_1.0.0.tar.gz",
  upgrade = "never"
)
```

If the remote download fails, download the archive through your browser and use the local installation above.

Manual mode can use local snapshots and an explicit annotation bundle; custom-only mode can operate without the companion package when an explicit feature mapping is supplied. Install the companion for the examples that discover bundled human resources.

#### Choose a network mode

| Mode | What it does | What the user provides |
|---|---|---|
| `none` | No network evidence | Nothing |
| `auto` | Uses compatible bundled human resources | `OmicsBagNetworkData` |
| `manual` | Combines selected built-in and custom sources | Source names and weights; local snapshots or custom sources as needed |
| `custom` | Uses user-defined evidence tables | `omicsbag_custom_source()` objects |

#### Built-in source names

`network_sources` accepts the following predefined adapter names:

| Source name | Evidence type | Public automatic resource | Manual input |
|---|---|---|---|
| `STRING` | Protein/gene interaction | Yes, when `OmicsBagNetworkData` is installed | Optional local STRING snapshot |
| `Reactome` | Pathway membership | Yes, when `OmicsBagNetworkData` is installed | Optional local Reactome snapshot |
| `SIGNOR` | Signaling relationships | Yes, when `OmicsBagNetworkData` is installed | Optional local SIGNOR snapshot |
| `KEGG` | Pathway membership | No public bundled snapshot | User-provided KEGG snapshot |
| `TargetScan` | miRNA target score | No public bundled score snapshot | User-provided TargetScan snapshot |
| `Hetionet` | Disease-specific network evidence | No automatic default | User-provided Hetionet snapshot and disease ID |

These names select OmicsBag's built-in parsers and scoring adapters; they are
not arbitrary database labels. A custom source name can also be selected in manual mode when defined in
`custom_sources`. For a database with a different format or scoring model,
use `network_prior = "custom"` and define it with
`omicsbag_custom_source()`.

#### Supported omics types and default network profiles

`omics_type` specifies the assay type used by the network module. Recognized aliases are normalized regardless of case, spaces, underscores or hyphens. The canonical names below are recommended.

| Canonical type | Accepted input examples | Default sources and initial weights |
|---|---|---|
| `RNA` | `RNA`, `RNA-seq`, `transcriptome`, `transcriptomics`, `gene_expression` | STRING 1/2, Reactome 1/2 |
| `PROTEIN` | `PROTEIN`, `PROT`, `proteomics`, `RPPA` | STRING 1/3, SIGNOR 1/3, Reactome 1/3 |
| `PHOSPHOPROTEIN` | `PHOSPHOPROTEIN`, `PHOS`, `PHOSPHO`, `phosphoproteomics` | SIGNOR 1/2, STRING 1/2 |
| `METHYLATION` | `METHYLATION`, `METH`, `DNA methylation` | STRING 1/2, Reactome 1/2 (gene mapping required) |
| `CNV` | `CNV`, `CNA`, `copy_number`, `copy_number_alteration` | STRING 1/2, Reactome 1/2 |
| `MUTATION` | `MUTATION`, `MUT`, `SNV` | STRING 1/2, Reactome 1/2 |
| `MIRNA` | `MIRNA`, `microRNA` | None; TargetScan via manual mode |
| `METABOLOMICS` | `METABOLOMICS`, `METAB`, `metabolite` | None; custom evidence |

Automatic mode selects built-in human network resources by assay type. Use `manual` to specify source combinations or source weights; `auto` does not accept `network_sources`, `network_source_weights` or `custom_sources`. It assigns equal weights to distinct evidence classes and divides each class weight equally among its sources. The table shows initial weights when all default sources are available and retained; effective weights are recalculated for the retained sources.

For miRNA, the public data package does not bundle TargetScan, and `auto` raises an error. Use `manual` with a TargetScan snapshot, source weights and appropriate mapping, or use `custom`. Metabolomics and unrecognized types have no default network sources; suitable custom evidence can be supplied. A block without a default source can remain neutral if other blocks retain usable sources; fitting stops if no usable source is retained anywhere. Hetionet is not part of any default profile; explicitly supplying a disease ID and a local snapshot enables it for compatible assays.

#### Automatic network priors for a single omics block

After installing the companion data package, inspect the default profile and check evidence coverage on the candidate feature set. `network_preflight()` uses `network_mode`, whereas `OmicsBag()` uses `network_prior`.

```r
omicsbag_network_defaults("RNA")
pre <- network_preflight(
  rownames(rna), omics_type = "RNA", network_mode = "auto",
  strength = 0.25, lower = 0.5, upper = 2
)
pre$source_summary[, c("source", "coverage", "status", "effective_weight")]

net <- OmicsBag(
  se, outcome = "response", family = "binomial", positive_class = "R",
  network_prior = "auto", omics_type = "RNA",
  bootstrap_replicates = 20, seed = 1
)
omicsbag_selected_features(net)
```

#### Main settings

| Argument | Default in `OmicsBag()` | Purpose |
| --- | --- | --- |
| `network_prior` | `"none"` | Enable `auto`, `manual` or `custom` mode explicitly. |
| `omics_type` | `NULL` | Assay type; specify it explicitly for single assays or use a named block-to-type vector. |
| `network_strength` | `0.25` | Strength of the evidence-to-prior transform (0 gives neutral weights; supported range 0–20). |
| `network_min_coverage` | `0.05` | Minimum model-feature evidence coverage for retaining a source. |
| `final_prior_bounds` | `c(0.5, 2)` | Bounds for final feature prior weights; require lower < 1 < upper and lower > 0. |
| `network_source_error_action` | `"warn_exclude"` for discovery; `"error"` when explicit snapshots, mappings, annotation bundles, sources, source weights or source options are supplied | Controls source-scoring errors; manual mode requires requested applicable sources to be available and pass coverage checks. |
| `feature_mapping` | `NULL` | Optional explicit feature-to-target mapping. |
| `annotation_bundle` | `NULL` | Use the bundled human annotation when required; supply a compatible local bundle if needed. |
| `network_sources`, `network_source_weights` | `NULL` | Specify sources and positive named weights in manual mode. |
| `network_snapshots` | `NULL` | Discover packaged sources or override selected paths. |
| `network_options` | `NULL` | Named list of source-specific scoring settings. |
| `custom_sources`, `hetionet_disease_id` | `NULL` | Supply external evidence or opt into disease-specific Hetionet scoring where applicable. |

The preflight example above passes `strength = 0.25, lower = 0.5, upper = 2` explicitly to match the main fit. The lower-level preflight helper has its own default bounds (`0.75` and `4/3`).

To change the STRING confidence threshold or the Opsahl degree/strength exponent, for example:

```r
net_tuned <- OmicsBag(
  se, outcome = "response", family = "binomial", positive_class = "R",
  network_prior = "auto", omics_type = "RNA",
  network_options = list(STRING = list(score_threshold = 700, centrality_alpha = 0.5)),
  network_strength = 0.25, network_min_coverage = 0.05,
  final_prior_bounds = c(0.5, 2), network_source_error_action = "error",
  bootstrap_replicates = 20, seed = 1
)
net_tuned$network_audit$source_summary
```

The STRING threshold is on the original 0–1000 score scale (default 700), not the rescaled 0–1 scale. Source-specific options can trigger raw snapshot scoring instead of the bundled precomputed cache, so the corresponding readable snapshot must be available.

#### Automatic priors for multiple omics blocks

`omics_type` maps user-defined block names to the canonical omics types supported by the network module. Names on the left must match the block names in `integrate_omics_data()`; values on the right specify the canonical types. For example, custom names `transcriptome` and `protein_panel` require `omics_type = c(transcriptome = "RNA", protein_panel = "PROTEIN")`. The example below uses the previously defined `RNA` and `PROTEIN` blocks.

```r
multi_net <- OmicsBag(
  se_multi, outcome = "response", family = "binomial", positive_class = "R",
  omics_groups = blocks$omics_groups,
  omics_type = c(RNA = "RNA", PROTEIN = "PROTEIN"),
  network_prior = "auto", size_prior = "none",
  bootstrap_replicates = 20, seed = 1
)
multi_net$network_audit$source_summary
omicsbag_selected_features(multi_net)
```

RNA and PROTEIN use their respective default profiles: STRING and Reactome for RNA, and STRING, SIGNOR and Reactome for PROTEIN. Inspect `block`, `source`, `coverage`, `status` and `effective_weight` in `source_summary` to verify the retained sources and their effective weights. Recognized block names can also be used to infer assay types; explicit mapping is recommended for custom block names. The automatic profile does not enable omics-size correction; set `size_prior` separately.

#### Combining network and omics-size priors

`network_prior = "auto"` constructs network-evidence priors separately for each omics block. `size_prior = "stabilized"` constructs a size prior from the number of candidate features in each block. These two priors can be enabled independently or together.

```r
multi_net_size <- OmicsBag(
  se_multi, outcome = "response", family = "binomial", positive_class = "R",
  omics_groups = blocks$omics_groups,
  omics_type = c(RNA = "RNA", PROTEIN = "PROTEIN"),
  network_prior = "auto", size_prior = "stabilized", size_gamma = 0.25,
  bootstrap_replicates = 20, seed = 1
)

multi_net_size$network_audit$source_summary
multi_net_size$settings$size_prior_block_weights
head(multi_net_size$network_prior$weights)
head(multi_net_size$penalty_factor)
omicsbag_selected_features(multi_net_size)
```

`effective_weight` represents the source weight within an omics block, `size_prior_block_weights` reports the block-size prior weights, and `network_prior$weights` contains the feature-level network prior weights. When both priors are enabled, OmicsBag combines the two feature-level weight vectors by an equally weighted geometric mean, followed by centering and bounding, before converting them to model penalties. `penalty_factor` reports the penalty factors for the complete candidate feature set. Network priors are mutually exclusive with `prior_features` and `prior_weights`.

For integrated inputs, explicit mapping IDs must include the block prefix; see [feature mapping](#map-assay-features-to-targets). To assign different built-in or custom sources to individual blocks, see [specifying network sources and weights for individual omics blocks](#specifying-network-sources-and-weights-for-individual-omics-blocks).

#### Select built-in sources manually

Use manual mode to choose a subset or assign custom source weights. The following uses only companion-provided resources:

```r
net_manual <- OmicsBag(
  se, outcome = "response", family = "binomial", positive_class = "R",
  network_prior = "manual", omics_type = "RNA",
  network_sources = c("STRING", "Reactome"),
  network_source_weights = c(STRING = 2, Reactome = 1),
  network_source_error_action = "error",
  bootstrap_replicates = 20, seed = 1
)
net_manual$network_audit$source_summary
```

The weights are normalized within each block (2/3 for STRING and 1/3 for Reactome when both sources are retained). For a custom-only prior, follow the complete [custom RNA example](#a-custom-prior-using-the-packaged-rna-assay). For platform-specific ID mapping or local snapshots (KEGG, TargetScan, Hetionet), see [Advanced network configuration](#4-advanced-network-configuration).

### 2.3 OOB aggregation

#### Default frequency aggregation

OOB is disabled by default. The basic fit returns one model-fit object; use `$results` for the ranking and `omicsbag_selected_features()` for the panel.

```r
freq <- OmicsBag(
  se, outcome = "response", family = "binomial", positive_class = "R",
  aggregation = "frequency", bootstrap_replicates = 20, seed = 1
)
head(freq$results)
```

#### Enable OOB weighting only

```r
oob <- OmicsBag(
  se, outcome = "response", family = "binomial", positive_class = "R",
  aggregation = "oob", oob_score_metric = "auc", oob_weight_strategy = "raw",
  bootstrap_replicates = 20, seed = 1
)
head(oob$results)
omicsbag_selected_features(oob)
oob$settings$aggregation
oob$settings$aggregation_fallback_reason
table(oob$bootstrap$summary$oob_failure_reason, useNA = "ifany")
```

`aggregation = "oob"` returns a single fit, not a list of frequency and OOB fits. The default OOB weighting strategy is `raw` after OOB is enabled.

| Strategy | Effect |
| --- | --- |
| `raw` (default) | Uses original non-negative performance skill weights. |
| `rank` | Ranks positive weights, normalizing their mean to one. |
| `shrink` | Shrinks valid-bag weights toward equal voting; invalid bags retain zero weight. |

For `shrink`, set `oob_gamma` (default 0.25, range 0–1) and `oob_weight_bounds` (default `c(0.75, 1.25)`).

| Outcome family | OOB skill metric |
| --- | --- |
| Binomial | AUC above chance (default) or Brier skill relative to the in-bag prevalence model |
| Gaussian | Prediction skill relative to the in-bag mean-only model |
| Cox | C-index above chance |
| Poisson | Deviance-based predictive skill relative to the in-bag mean |
| Multinomial | Log-loss skill (default), Brier skill or accuracy above the majority-class baseline |
| Mgaussian | Average response-level predictive skill |

Use `oob_score_metric = "auc"` or `"brier"` for binary outcomes; use `oob_multiclass_metric = "logloss"`, `"brier"` or `"accuracy"` for multiclass outcomes. `oob_min_class = 5` and `oob_min_event = 5` are the default OOB scoring thresholds for classification and survival, respectively. For Cox scoring, the five events must occur among the patients left out of that draw. The diagnostic table above shows why individual bags could or could not be scored.

#### Return both rankings from the same bootstrap ensemble

`aggregation = "both"` returns both rankings from one shared set of bootstrap fits. Frequency counts selections. OOB aggregation weights each fit’s vote by its performance on samples left out of that draw. Choose `"raw"`, `"rank"` or `"shrink"` through `oob_weight_strategy`. OOB requires sampling with replacement, a fixed alpha (no `alpha_grid`), and no `cv_group`. `both` supports CEP and PST, not PERT, and requires `permutation = FALSE`. The per-draw AUC used here is a voting input. Estimate the predictive performance of a selected panel on held-out samples, repeating feature selection within each training split.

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

| Returned object | Access |
| --- | --- |
| Frequency branch | `both$frequency$results`, `omicsbag_selected_features(both$frequency)` |
| OOB branch | `both$oob$results`, `omicsbag_selected_features(both$oob)` when non-NULL |
| Shared fit information | `both$shared` (bootstrap, tuning, penalties and network information) |
| Overall configuration | `both$settings` |

If all OOB weights are zero, a single OOB run returns a frequency fallback and records the reason in its settings. For `both`, the frequency branch remains available and `both$oob` is `NULL`. Always check the effective aggregation before interpreting the score.

## 3. Feature selection cutoffs

| Rule | How the panel is selected | What to inspect |
| --- | --- | --- |
| CEP (default) | Finds an elbow in the ranked score curve. | Effective method and fallback reason if no elbow is retained. |
| Frequency-PST | Tests integer selection counts against a shared binomial null under frequency aggregation; adjusted values are exploratory selection thresholds. | `frequency`, `pst_p_value` and `pst_p_adjust`. |
| OOB-PST | Converts each OOB weighted selection rate to a half-up equivalent count on the valid-bootstrap scale, then applies the binomial PST operator. This remains exploratory. | `weighted_selection_rate`, `pst_equivalent_count`, `pst_p_value`, `pst_p_adjust` and `fit$inference$pst$calibration`. |
| PERT | Repeats selection after permuting outcomes. Uses frequency aggregation. | Empirical `p_value` and adjusted `p_adjust` in the result table. |

### CEP: default elbow-based panel

```r
cep <- OmicsBag(
  se, outcome = "response", family = "binomial", positive_class = "R",
  selection_method = "CEP", cep_elbow = "middle", kneedle_sensitivity = 10,
  bootstrap_replicates = 20, seed = 1
)
omicsbag_selected_features(cep)
cep$settings$selection_method_effective
```

`cep_elbow` can be `"first"`, `"middle"` (default) or `"last"`. If CEP cannot identify an elbow, OmicsBag switches to PST and records the fallback. A panel can be empty.

### PST and PERT: statistical selection rules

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
  bootstrap_replicates = 20, permutation_replicates = 20,
  max_permutation_replicates = 20, seed = 1
)
omicsbag_selected_features(pert)
```

PERT uses frequency aggregation and requires fixed alpha, ungrouped cross-validation and no outcome-dependent filtering. This example allows 20 attempts and requires 20 valid permutations. It stops with an error if any permutation is invalid. For an analysis, choose a budget appropriate to the required P-value resolution.

### Inspect the effective rule and fallback

For an empty panel, inspect `single$status$inference`, `single$settings$selection_method_effective` and `single$settings$cutoff_fallback_reason`. For a combined fit, inspect these fields on the relevant branch.

## 4. Advanced network configuration

The following sections extend the network module with platform-specific mappings, source mixtures and external database formats. Run the input setup in Section 1 first. Local snapshot paths and custom files are templates that must be supplied by the user.

### Map assay features to targets

The tables below illustrate the mapping schema. Use identifiers validated for your platform and annotation release.

#### Mapping-file contract

Create a tab-delimited file called `feature_mapping.tsv`:

| feature_id | omics_type | target_id | target_id_type |
|---|---|---|---|
| ENSG00000141510.17 | RNA | TP53 | symbol |
| ENSG00000146648.15 | RNA | EGFR | symbol |
| A05000 | PROTEIN | EGFR | symbol |
| A02000 | PROTEIN | AKT1 | symbol |
| probe_A | METHYLATION | TP53 | symbol |
| probe_B | METHYLATION | TP53 | symbol |
| hsa-miR-21-5p | MIRNA | miR-21 | targetscan_family |

| Column | Meaning | Example |
|---|---|---|
| `feature_id` | Exact row name in the assay matrix | `A05000` |
| `omics_type` | Assay type | `PROTEIN` |
| `target_id` | Biological/network target | `EGFR` |
| `target_id_type` | Identifier namespace | `symbol` |

Required columns are `feature_id`, `omics_type`, and `target_id`.
`target_id_type` is strongly recommended for reproducible analysis. Common
values are `symbol`, `ensembl_gene`, `entrez`, `uniprot`,
`methylation_probe`, `mature_name`, `targetscan_family`, and `raw`.

#### One-to-many mappings

One feature may map to multiple genes. For example, a methylation probe can be
represented by multiple rows:

| feature_id | omics_type | target_id | target_id_type |
|---|---|---|---|
| probe_A | METHYLATION | TP53 | symbol |
| probe_A | METHYLATION | MDM2 | symbol |

OmicsBag keeps the one-to-many relationship, scores each target, and averages
source evidence back to the original model feature. RPPA features remain
separate even when they map to one gene:

| feature_id | omics_type | target_id | target_id_type |
|---|---|---|---|
| AKT_pS473 | PHOSPHOPROTEIN | AKT1 | symbol |
| AKT_pT308 | PHOSPHOPROTEIN | AKT1 | symbol |
| AKT_total | PROTEIN | AKT1 | symbol |

For the packaged RNA example, the row names are gene symbols. The following creates a mapping file that can also be used in the manual RNA examples below. For prefixed multi-omics data, use the full assay row name as `feature_id`.

```r
mapping <- data.frame(
  feature_id = rownames(rna), omics_type = "RNA",
  target_id = rownames(rna), target_id_type = "symbol"
)
write.table(mapping, "feature_mapping.tsv", sep = "\t", row.names = FALSE, quote = FALSE)
report <- network_preflight(rownames(rna), omics_type = "RNA", feature_mapping = mapping)
report$source_summary[, c("source", "coverage", "status", "effective_weight")]
```

Coverage measures the fraction of assay features with usable source evidence.
Inspect the status and effective weight for each retained source. These cases
are different:

- A feature can map to a known gene and still lack evidence in a particular
  retained source; that source contributes neutral evidence for that feature.
- A source whose overall coverage is below the threshold, or whose snapshot
  cannot be read, is excluded from the later source combination when exclusion
  is allowed.
- In the manual examples below, `network_source_error_action = "error"`
  makes a source failure stop the fit rather than exclude that source.

### Manually combining network sources

#### Combining built-in sources using fixed weights

The `auto` mode uses predefined omics-specific network profiles. Set `network_prior = "manual"` to select network sources and specify their relative weights. Manual mode can discover built-in network resources from the installed `OmicsBagNetworkData` package.

The following example reuses the RNA data and feature mapping prepared above and assigns weights of 3/4 and 1/4 to STRING and Reactome, respectively.

```r
fit_mixed_sources <- OmicsBag(
  se, outcome = "response", family = "binomial", positive_class = "R",
  network_prior = "manual", omics_type = "RNA",
  network_sources = c("STRING", "Reactome"),
  network_source_weights = c(STRING = 0.75, Reactome = 0.25),
  feature_mapping = mapping,
  network_source_error_action = "error",
  bootstrap_replicates = 20, seed = 1
)

fit_mixed_sources$network_audit$source_summary
head(fit_mixed_sources$network_prior$weights)
omicsbag_selected_features(fit_mixed_sources)
```

When both sources are retained, their effective weights are:

| Network source | Effective weight |
|---|---:|
| STRING | 0.75 |
| Reactome | 0.25 |

The `network_source_weights` argument accepts a named vector of positive values and automatically normalizes the weights. Thus, `c(STRING = 3, Reactome = 1)` is equivalent to the configuration above. Weight names should match the selected source names. To omit a source, remove it from both the source list and the weight vector.

When different omics blocks require different source combinations, supply named lists to `network_sources` and `network_source_weights` to specify the sources and relative weights for each block. Weights are normalized independently within each omics block.

The `effective_weight` column in `source_summary` represents the contribution of each retained source within its omics block. The `network_prior$weights` component returns the feature-level network prior weights after evidence transformation and integration.

Manual mode also supports local database resources and source-specific snapshot overrides through `network_snapshots`. See [Local database snapshot formats](#local-database-snapshot-formats) for details.

#### Combining a custom source with built-in databases

There are two different uses of `custom_sources`:

| Configuration | Meaning |
|---|---|
| `network_prior = "custom"` | Automatically combines applicable custom sources only |
| `network_prior = "manual"` plus `custom_sources` | Explicitly combines custom and built-in sources with user-defined weights |

Therefore, if a custom evidence table should contribute one third of the
prior together with STRING and Reactome, use manual mode and include the
custom source name in both `network_sources` and `network_source_weights`:

```r
my_interactions <- omicsbag_custom_source(
  data.frame(
    source_id = c("TP53", "EGFR", "KRAS"),
    target_id = c("MDM2", "GRB2", "BRAF"),
    weight = c(0.92, 0.85, 0.80),
    stringsAsFactors = FALSE
  ),
  evidence_type = "interaction",
  id_type = "target_id"
)

fit_custom_plus_built_in <- OmicsBag(
  data = se,
  outcome = "response",
  family = "binomial",
  positive_class = "R",
  network_prior = "manual",
  omics_type = "RNA",
  network_sources = c("my_interactions", "STRING", "Reactome"),
  network_source_weights = c(
    my_interactions = 1/3,
    STRING = 1/3,
    Reactome = 1/3
  ),
  custom_sources = list(my_interactions = my_interactions),
  feature_mapping = "feature_mapping.tsv",
  network_source_error_action = "error",
  bootstrap_replicates = 20,
  seed = 1
)

fit_custom_plus_built_in$network_audit$source_summary
head(fit_custom_plus_built_in$network_prior$weights)
omicsbag_selected_features(fit_custom_plus_built_in)
```

The custom source name must not reuse a built-in name such as `STRING`,
`KEGG`, or `Reactome`. To use another mixture, change the three source-related
arguments in the complete `OmicsBag()` call above; do not run those arguments
as standalone assignments.

The same rules apply: named local snapshot paths override only their named
built-in sources, while omitted built-in sources are discovered from
`OmicsBagNetworkData`. The selected source names and weight names must match
exactly.

#### Specifying network sources and weights for individual omics blocks

`network_prior` is a model-level setting rather than a separate mode for each block. To use the default built-in sources for RNA and custom evidence for protein, select `manual` and specify sources and weights for each block using named lists. Manual mode still discovers installed built-in snapshots automatically, although its scoring route may differ from the precomputed cache used by `auto`.

The example reuses `blocks` and `se_multi`. RNA uses STRING and Reactome (1/2 each), and PROTEIN uses only `custom_protein` (weight 1). The custom scores are illustrative; higher scores indicate stronger evidence. The original toy feature IDs are gene symbols, so `target_id_type` in `blocks$feature_mapping` is explicitly set to `"symbol"`. For other datasets, use platform-appropriate identifiers. The `omics_groups` and `omics_type` arguments of the custom source restrict it to the designated protein block.

```r
protein_scores <- data.frame(
  feature_id = c("TP53", "EGFR", "AKT1"),
  score = c(0.9, 0.7, 0.5)
)
custom_protein <- omicsbag_custom_source(
  protein_scores, evidence_type = "feature_score",
  id_type = "target_id", score_direction = "higher",
  omics_type = "PROTEIN", omics_groups = "PROTEIN"
)

multi_mapping <- blocks$feature_mapping
multi_mapping$target_id_type <- "symbol"

multi_mixed <- OmicsBag(
  se_multi, outcome = "response", family = "binomial", positive_class = "R",
  omics_groups = blocks$omics_groups,
  omics_type = c(RNA = "RNA", PROTEIN = "PROTEIN"),
  network_prior = "manual",
  network_sources = list(
    RNA = c("STRING", "Reactome"),
    PROTEIN = "custom_protein"
  ),
  network_source_weights = list(
    RNA = c(STRING = 1, Reactome = 1),
    PROTEIN = c(custom_protein = 1)
  ),
  custom_sources = list(custom_protein = custom_protein),
  feature_mapping = multi_mapping,
  network_source_error_action = "error",
  bootstrap_replicates = 20, seed = 1
)

multi_mixed$network_audit$source_summary
omicsbag_selected_features(multi_mixed)
```

| Omics block | Sources | Normalized source weights |
|---|---|---|
| RNA | STRING, Reactome | 1/2, 1/2 |
| PROTEIN | custom_protein | 1 |

To combine built-in networks and custom evidence in the protein block, specify all four sources in the same manual mode:

```r
multi_mixed_plus <- OmicsBag(
  se_multi, outcome = "response", family = "binomial", positive_class = "R",
  omics_groups = blocks$omics_groups,
  omics_type = c(RNA = "RNA", PROTEIN = "PROTEIN"),
  network_prior = "manual",
  network_sources = list(
    RNA = c("STRING", "Reactome"),
    PROTEIN = c("STRING", "SIGNOR", "Reactome", "custom_protein")
  ),
  network_source_weights = list(
    RNA = c(STRING = 1, Reactome = 1),
    PROTEIN = c(STRING = 1, SIGNOR = 1, Reactome = 1, custom_protein = 1)
  ),
  custom_sources = list(custom_protein = custom_protein),
  feature_mapping = multi_mapping,
  network_source_error_action = "error",
  bootstrap_replicates = 20, seed = 1
)

multi_mixed_plus$network_audit$source_summary
omicsbag_selected_features(multi_mixed_plus)
```

After within-block normalization, each RNA source has weight 1/2 and each PROTEIN source has weight 1/4 when all sources are retained. Weights are normalized independently within each block; inspect `network_audit$source_summary` for effective weights and evidence coverage. To apply size correction as well, add `size_prior = "stabilized", size_gamma = 0.25` to the call.

### Custom evidence tables

Use `network_prior = "custom"` when the source is not one of the built-in
adapters. Supported input formats are data frames, TSV/TXT, CSV, JSON, JSONL,
and GMT.

#### Custom-source file contract

The file must contain biological evidence, not the model matrix itself. The
minimum columns depend on `evidence_type`:

| `evidence_type` | Required columns | Optional columns | Typical use |
|---|---|---|---|
| `interaction` | `source_id`, `target_id` | `weight` | PPI, signaling, TF-target edges |
| `pathway` | `feature_id`, `set_id` | None | Gene/pathway membership |
| `regulatory_score` | `regulator_id`, `target_id`, `score` | None | miRNA or regulator target scores |
| `feature_score` | `feature_id`, `score` | None | Already aggregated feature-level evidence |

Identifiers in the file must use the same namespace as the supplied
`feature_mapping` or the built-in annotation. For example, if the mapping uses
gene symbols, the source file should also use gene symbols. Do not put sample
columns or outcome values in a custom-source file.

#### A custom prior using the packaged RNA assay

This example uses only the main package and the RNA assay from the first fit. The four scores illustrate the input format. Replace them with externally defined evidence for your study.

```r
scores <- data.frame(
  feature_id = c("TP53", "MYC", "KRAS", "STAT3"), score = c(4, 3, 2, 1)
)
panel <- omicsbag_custom_source(
  scores, evidence_type = "feature_score", id_type = "target_id"
)
sources <- list(example_panel = panel)
raw_mapping <- data.frame(
  feature_id = rownames(rna), omics_type = "RNA",
  target_id = rownames(rna), target_id_type = "raw"
)
check <- network_preflight(
  rownames(rna), omics_type = "RNA", network_mode = "custom",
  feature_mapping = raw_mapping, custom_sources = sources
)
check$source_summary[, c("source", "coverage", "status", "effective_weight")]
custom_fit <- OmicsBag(
  se, outcome = "response", family = "binomial", positive_class = "R",
  network_prior = "custom", omics_type = "RNA",
  feature_mapping = raw_mapping, custom_sources = sources,
  bootstrap_replicates = 20, seed = 1
)
w <- custom_fit$network_prior$weights
prior_diagnostics(w)$summary
head(custom_fit$results[, c("feature", "frequency", "score")])
omicsbag_selected_features(custom_fit)
```

#### Example interaction file

Create a tab-delimited file named `my_interactions.tsv`:

```text
source_id	target_id	weight
TP53	MDM2	0.92
EGFR	GRB2	0.85
KRAS	BRAF	0.80
```

```r
# Interaction evidence
interactions <- data.frame(
  source_id = c("TP53", "EGFR", "KRAS"),
  target_id = c("MDM2", "GRB2", "BRAF"),
  weight = c(0.92, 0.85, 0.80)
)

write.table(
  interactions, "my_interactions.tsv",
  sep = "\t", row.names = FALSE, quote = FALSE
)
```

Read it and use it as a custom source:

```r
my_interactions <- omicsbag_custom_source(
  "my_interactions.tsv",
  evidence_type = "interaction",
  id_type = "symbol"
)

fit <- OmicsBag(
  data = se,
  outcome = "response",
  family = "binomial",
  positive_class = "R",
  network_prior = "custom",
  omics_type = "RNA",
  custom_sources = list(my_interactions = my_interactions),
  feature_mapping = "feature_mapping.tsv",
  bootstrap_replicates = 100,
  seed = 1
)
```

The same source can be combined with built-in sources in manual mode:

```r
fit <- OmicsBag(
  data = se,
  outcome = "response",
  family = "binomial",
  positive_class = "R",
  network_prior = "manual",
  omics_type = "RNA",
  network_sources = c("my_interactions", "STRING"),
  network_source_weights = c(
    my_interactions = 1/2,
    STRING = 1/2
  ),
  custom_sources = list(my_interactions = my_interactions),
  feature_mapping = "feature_mapping.tsv",
  network_source_error_action = "error",
  bootstrap_replicates = 20,
  seed = 1
)
```

#### Pathway/GMT file

For a pathway table, create `my_pathways.tsv` with one row per feature--set
membership:

```text
feature_id	set_id
TP53	DNA_REPAIR
EGFR	RTK_SIGNALING
KRAS	MAPK_SIGNALING
```

```r
pathways <- data.frame(
  feature_id = c("TP53", "EGFR", "KRAS"),
  set_id = c("DNA_REPAIR", "RTK_SIGNALING", "MAPK_SIGNALING")
)

write.table(
  pathways, "my_pathways.tsv",
  sep = "\t", row.names = FALSE, quote = FALSE
)
```

A larger collection can be stored as a GMT file, with one set per line:

```text
DNA_REPAIR	DNA repair genes	TP53	BRCA1	ATM
RTK_SIGNALING	Receptor tyrosine kinase genes	EGFR	ERBB2	GRB2
MAPK_SIGNALING	MAPK pathway genes	KRAS	BRAF	MAP2K1
```

```r
gmt <- c(
  "DNA_REPAIR\tDNA repair genes\tTP53\tBRCA1\tATM",
  "RTK_SIGNALING\tReceptor tyrosine kinase genes\tEGFR\tERBB2\tGRB2",
  "MAPK_SIGNALING\tMAPK pathway genes\tKRAS\tBRAF\tMAP2K1"
)

writeLines(gmt, "my_pathways.gmt")
```
Use either form as follows:

```r
pathway_source <- omicsbag_custom_source(
  "my_pathways.tsv",
  evidence_type = "pathway",
  columns = c(feature_id = "feature_id", set_id = "set_id"),
  id_type = "symbol"
)
```

For GMT, omit `columns`:

```r
pathway_source <- omicsbag_custom_source(
  "my_pathways.gmt",
  evidence_type = "pathway",
  id_type = "symbol"
)
```

#### Quantitative regulatory evidence

Create `regulatory_scores.tsv`:

```text
regulator_id	target_id	score
miR-21	PTEN	-0.68
miR-21	TP53	-0.42
```

```r
regulatory_scores <- data.frame(
  regulator_id = c("miR-21", "miR-21"),
  target_id = c("PTEN", "TP53"),
  score = c(-0.68, -0.42)
)

write.table(
  regulatory_scores, "regulatory_scores.tsv",
  sep = "\t", row.names = FALSE, quote = FALSE
)
```

This example uses `miR-21` as the regulator and `PTEN`/`TP53` as its target
genes. The adapter aggregates quantitative regulator-to-target evidence for
features mapped to the regulator ID; it is not a way to directly assign the
same score to the target-gene rows in an RNA assay.

```r
reg_source <- omicsbag_custom_source(
  "regulatory_scores.tsv", evidence_type = "regulatory_score",
  id_type = "target_id",
  columns = c(regulator_id = "regulator_id",
              target_id = "target_id", score = "score"),
  score_direction = "lower"
)
```

Use `regulatory_score` only when the numeric score has a declared biological
direction. A binary TF-target or signaling table should normally use
`interaction` instead.

#### Feature-level score file

If the external database has already been aggregated to one score per model
feature, use `feature_score`. Create `my_feature_scores.tsv`:

```text
feature_id	score
TP53	0.91
EGFR	0.76
KRAS	0.44
```

```r
feature_scores <- data.frame(
  feature_id = c("TP53", "EGFR", "KRAS"),
  score = c(0.91, 0.76, 0.44)
)

write.table(
  feature_scores, "my_feature_scores.tsv",
  sep = "\t", row.names = FALSE, quote = FALSE
)
```

```r
feature_score_source <- omicsbag_custom_source(
  "my_feature_scores.tsv",
  evidence_type = "feature_score",
  id_type = "symbol",
  score_direction = "higher"
)

fit <- OmicsBag(
  data = se,
  outcome = "response",
  family = "binomial",
  positive_class = "R",
  network_prior = "custom",
  omics_type = "RNA",
  custom_sources = list(external_score = feature_score_source),
  feature_mapping = "feature_mapping.tsv",
  bootstrap_replicates = 100,
  seed = 1
)
```

Use `feature_score` only when the score direction, scale, and aggregation
procedure are documented. OmicsBag applies its common bounded prior transform
after reading the evidence; it does not infer whether a larger external score
means stronger or weaker evidence.

### Local snapshot formats

These adapters remain in OmicsBag, but their raw snapshots are intentionally
not bundled in the public network-data package. Download a frozen release from
the official source, record its version/checksum, and pass the local directory
through `network_snapshots`.

#### KEGG

Required directory:

```text
KEGG_human/
├── hsa_pathway_links.tsv
└── hsa_genes.tsv
```

The first two columns of the links file are gene and pathway:

| gene_id | pathway_id |
|---|---|
| hsa:7157 | path:hsa04115 |
| hsa:1956 | path:hsa04010 |

The first column of the genes file is the KEGG gene ID and the last column is
the description:

| gene_id | description |
|---|---|
| hsa:7157 | TP53, tumor protein p53 |
| hsa:1956 | EGFR, epidermal growth factor receptor |

Download the raw files from the KEGG REST endpoints:

- [KEGG REST gene--pathway links](https://rest.kegg.jp/link/pathway/hsa)
- [KEGG REST human gene list](https://rest.kegg.jp/list/hsa)

Save them as `hsa_pathway_links.tsv` and `hsa_genes.tsv` in the same local
directory. The parser reads the first two columns of each file and does not
require a header. KEGG redistribution and FTP access may require an agreement
or subscription, so check the applicable terms before redistribution.

```r
kegg_fit <- OmicsBag(
  data = se, outcome = "response", family = "binomial",
  positive_class = "R", network_prior = "manual",
  network_sources = "KEGG",
  network_source_weights = c(KEGG = 1),
  network_snapshots = c(KEGG = "path/to/KEGG_human"),
  feature_mapping = "feature_mapping.tsv",
  network_source_error_action = "error",
  bootstrap_replicates = 100, seed = 1
)
```

For gene-symbol assay rows such as `TP53` and `EGFR`, the parser can resolve
symbols from the description column in `hsa_genes.tsv`. For controlled mapping,
provide Entrez Gene IDs such as `7157` (TP53) and `1956` (EGFR) with
`target_id_type = "entrez"` in `feature_mapping.tsv`. OmicsBag adds the
`hsa:` prefix when mapping these genes to the KEGG snapshot.

#### TargetScan

TargetScan is used for miRNA features. A target-level snapshot needs:

```text
TargetScan_human/
└── Predicted_Targets_Context_Scores.default_predictions.txt
```

Required columns include:

| miR Family | Gene Symbol | Cumulative weighted context++ score |
|---|---|---:|
| miR-21 | TP53 | -0.42 |
| miR-21 | PTEN | -0.68 |

The adapter also accepts a TargetScan v8 site-level table with `miRNA`,
`Gene Symbol`, and `weighted context++ score`, together with
`miR_Family_Info.txt` containing `miR family`, `MiRBase ID`, and `Species ID`.

| feature_id | omics_type | target_id | target_id_type |
|---|---|---|---|
| hsa-miR-21-5p | MIRNA | miR-21 | targetscan_family |

A table containing only family names or predicted targets without a usable
context++ score is provenance/family annotation only; it is not sufficient for
automatic TargetScan scoring.

Download the raw file from the
[TargetScan data-download page](https://www.targetscan.org/cgi-bin/targetscan/data_download.vert72.cgi).
Place `Predicted_Targets_Context_Scores.default_predictions.txt` in the local
directory. The download page may require browser access or a current
TargetScan session; OmicsBag does not download this file automatically.

The following is a template for a separate miRNA analysis. It requires a
miRNA assay object named `miRNA_se`, a response column, matching feature
mapping rows, and the local TargetScan snapshot described above; it does not
continue directly from the packaged RNA example.

```r
# miRNA_se is your miRNA assay with a response column. Match its row names here.
targetscan_mapping <- data.frame(
  feature_id = c("hsa-miR-21-5p", "hsa-let-7a-5p"),
  omics_type = "MIRNA",
  target_id = c("miR-21", "let-7"),
  target_id_type = "targetscan_family",
  stringsAsFactors = FALSE
)

targetscan_fit <- OmicsBag(
  data = miRNA_se,
  outcome = "response", family = "binomial", positive_class = "R",
  network_prior = "manual",
  network_sources = "TargetScan",
  network_source_weights = c(TargetScan = 1),
  network_snapshots = c(TargetScan = "path/to/TargetScan_human"),
  feature_mapping = targetscan_mapping,
  network_source_error_action = "error",
  bootstrap_replicates = 100, seed = 1
)
```

The target-level file must contain `miR Family`, `Gene Symbol`, and a
context++ score column such as `Cumulative weighted context++ score`. A v8
site-level file is also supported when `miR_Family_Info.txt` is present in the
same directory.

#### Hetionet

`Hetionet` is a predefined built-in adapter, not a user-defined source name.
It is disease-specific and is never included in the default automatic
profile. To use it, select `network_sources = "Hetionet"` (or include it in a
larger source vector), provide `hetionet_disease_id`, and supply a readable
local snapshot. A local snapshot needs:

```text
Hetionet_v1/
├── hetionet-v1.0-nodes.tsv
└── hetionet-v1.0-edges.sif.gz
```

The nodes table must contain `id`, `name`, and `kind`. The edges table must
contain `source`, `metaedge`, and `target`:

| source | metaedge | target |
|---|---|---|
| Gene::123 | GiG | Gene::456 |
| Disease::DOID:xxxx | DaG | Gene::123 |

Use the exact disease node ID, including the `Disease::` prefix; free-text
disease names and bare `DOID:...` values are not resolved:

```r
fit <- OmicsBag(
  data = se, outcome = "response", family = "binomial",
  positive_class = "R", network_prior = "manual",
  network_sources = "Hetionet",
  network_source_weights = c(Hetionet = 1),
  network_snapshots = c(Hetionet = "snapshots/Hetionet_v1"),
  hetionet_disease_id = "Disease::DOID:xxxx",
  feature_mapping = "feature_mapping.tsv"
)
```

Hetionet can also be combined with other sources. For example, the following
uses local KEGG and Hetionet snapshots while discovering STRING from
`OmicsBagNetworkData`:

```r
fit_with_disease_network <- OmicsBag(
  data = se,
  outcome = "response",
  family = "binomial",
  positive_class = "R",
  network_prior = "manual",
  network_sources = c("STRING", "KEGG", "Hetionet"),
  network_source_weights = c(
    STRING = 1/2,
    KEGG = 1/4,
    Hetionet = 1/4
  ),
  network_snapshots = c(
    KEGG = "path/to/KEGG_human",
    Hetionet = "path/to/Hetionet_v1"
  ),
  hetionet_disease_id = "Disease::DOID:xxxx",
  feature_mapping = "feature_mapping.tsv",
  network_source_error_action = "error",
  bootstrap_replicates = 100,
  seed = 1
)
```

In this example, STRING is discovered from the installed public data package,
while KEGG and Hetionet are read from the two local directories. If the data
package is not installed, also provide a local STRING directory. Hetionet
requires an exact node ID including the `Disease::` prefix; a disease name or
a bare `DOID:...` value is not sufficient.

Download the raw files from the
[Hetionet TSV directory](https://github.com/hetio/hetionet/tree/main/hetnet/tsv):

- `hetionet-v1.0-nodes.tsv`
- `hetionet-v1.0-edges.sif.gz`

Pass either the repository root or its `hetnet/tsv` directory through
`network_snapshots`. Hetionet is disease-specific and is not part of any
default automatic profile. Providing `hetionet_disease_id` and a readable
local Hetionet snapshot also enables it in `auto` mode for compatible
gene-level omics blocks.

## 5. Reproducibility

For a paired learner comparison, reuse the same sample-level fold assignments and bootstrap draws. Here the two fits differ in alpha.

```r
set.seed(41)
folds <- integer(ncol(se))
for (ids in split(seq_along(folds), clinical[colnames(se), "response"])) {
  folds[ids] <- sample(rep(1:5, length.out = length(ids)))
}
lasso <- OmicsBag(
  se, outcome = "response", family = "binomial", positive_class = "R",
  nfolds = 5, foldid = folds, keep_bootstrap_indices = TRUE,
  bootstrap_replicates = 20, seed = 1
)
elastic <- OmicsBag(
  se, outcome = "response", family = "binomial", positive_class = "R",
  learner = omicsbag_glmnet(alpha = 0.5), nfolds = 5, foldid = folds,
  bootstrap_indices = lasso$bootstrap$indices, bootstrap_replicates = 20, seed = 1
)
lapply(list(LASSO = lasso, elastic_net = elastic), omicsbag_selected_features)
```

Record the input files, sequence of sample IDs, R and package versions, seed, learner settings and network snapshot identifiers alongside the results.

```r
omicsbag_session_info()
saveRDS(list(lasso = lasso, elastic = elastic, folds = folds), "paired_models.rds")
```
