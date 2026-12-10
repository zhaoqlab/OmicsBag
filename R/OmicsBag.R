utils::globalVariables(c(
  "frequency", "difference", "threshold", "feature", "score", "selected"
))

.permutation_maxT_adjust <- function(observed, permutation_max_score) {
  observed <- as.numeric(observed)
  permutation_max_score <- as.numeric(permutation_max_score)
  if (!length(observed) || !length(permutation_max_score) ||
      any(!is.finite(observed)) || any(!is.finite(permutation_max_score))) {
    stop("observed and permutation_max_score must be non-empty finite vectors",
         call. = FALSE)
  }
  (1 + vapply(observed, function(score)
    sum(permutation_max_score >= score), integer(1L))) /
    (length(permutation_max_score) + 1)
}

.omicsbag_empty_result <- function(feature_names, aggregation, selection_method,
                                  permutation_calibration = FALSE) {
  result <- data.frame(
    feature = feature_names,
    frequency = 0L,
    score = 0,
    score_type = if (aggregation == "oob") "oob_weighted" else "frequency",
    stringsAsFactors = FALSE
  )
  if (selection_method == "PST") {
    result$pst_p_value <- 1
    result$pst_p_adjust <- 1
    result$pst_equivalent_count <- 0L
  }
  if (isTRUE(permutation_calibration)) {
    result$permutation_p_value <- 1
    result$permutation_p_adjust <- 1
    result$permutation_max_t_adjust <- 1
  }
  if (selection_method == "PERT") {
    result$p_value <- 1
    result$p_adjust <- 1
  }
  if (aggregation == "oob") result$weighted_selection_rate <- 0
  result
}

#' One-step main function of OmicsBag framework
#'
#' A one-step bootstrap feature-selection framework. Model fitting is delegated
#' to a lightweight learner adapter; \code{glmnet} is the reference learner,
#' while alternative machine-learning algorithms can implement the same fit,
#' predict, selected-feature, importance, and capability contract. Several
#' cutoff methods (exploratory PST, CEP, and empirical PERT) are available for
#' the observed bootstrap selection score.
#'

#'
#' @param data A \code{SummarizedExperiment} with features in rows, samples in
#'   columns, and outcome columns in \code{colData(data)}. OmicsBag uses the
#'   first assay and converts it with \code{as.matrix()} before fitting; for
#'   multi-assay objects, place the intended assay first. Delayed or sparse
#'   assays may therefore be materialized as dense matrices in memory.
#' @param outcome Variables which must be the column name of the outcome variables matrix were used to construct models.
#' @param positive_class Class label to encode as 1 for binomial outcomes.
#'   Supplying this is strongly recommended whenever the class labels have
#'   clinical meaning. If NULL, numeric 0/1 keeps 1 as the positive class;
#'   other two-class outcomes require an explicit \code{positive_class} so
#'   clinically meaningful class direction is never guessed.
#' @param bootstrap_replicates Number of bootstrap replicates. The default is
#'   1000; smaller values reduce runtime but may produce less stable selection.
#' @param bootstrap_replace Logical; sample with replacement in each bootstrap replicate.
#' @param bootstrap_sample_ratio Positive bootstrap sample-size ratio relative to the input sample count; default 1.
#' @param learner \code{"glmnet"} (default) uses \code{omicsbag_glmnet()}; otherwise an
#'   object created by \code{omicsbag_learner()}. The current reference learner
#'   is glmnet. Alternative learners must explicitly declare supported outcome
#'   families and optional capabilities such as feature-prior penalties and OOB
#'   performance scoring.
#' @param family Character specifying the outcome format. `binomial` and
#'   `multinomial` require one outcome column and exactly two, or at least
#'   three, observed classes, respectively. `gaussian` and `poisson` require
#'   one numeric outcome column; Poisson values should be non-negative integer
#'   counts. `mgaussian` requires at least two numeric outcome columns. `cox`
#'   requires exactly two columns in `time, status` order; event coding is
#'   controlled by `cox_event`.
#' @param cox_event The original value in the Cox status column that denotes an
#'   observed event and is encoded as 1. The default is `1`; set
#'   `cox_event = 2` for data using the common 1=censored, 2=event convention.
#'   The selected event label and the complete mapping are stored in
#'   `outcome_mapping`.
#' @param final_prior_bounds Two finite positive values \code{c(lower, upper)}
#'   defining the allowed final biological-prior range. The default is
#'   \code{c(0.5, 2)} and applies consistently to generated, direct, and
#'   combined priors.
#' @param min_bootstrap_fit_rate Minimum fraction of valid bootstrap model fits
#'   required for the observed bagging run and for each permutation-calibration
#'   run. Default 0.5.
#' @param min_valid_permutation_rate Minimum fraction of valid outcome-permutation replicates required for empirical inference.
#' @param covariates optional clinical covariate data for Cox
#'   models. Covariates are unpenalized adjustment variables and are not part
#'   of the OmicsBag feature vote or feature-selection counts; they must have
#'   one row per sample and are only valid when `family == "cox"`.
#'   Character and factor columns are dummy encoded; meaningful row names are
#'   aligned to the `SummarizedExperiment` sample names. Automatically generated
#'   data-frame row names are interpreted positionally; explicit row names,
#'   including numeric-looking IDs such as `"1"`, are matched by sample name.
#' @param permutation logical; for CEP/PST, add full outcome-permutation calibration. PERT already performs permutation internally.
#' @param keep_permutation_scores logical; retain valid feature-by-permutation score matrices.
#' @param selection_method Cutoff/inference method: \code{"CEP"}, \code{"PST"}, or \code{"PERT"}. CEP is the default; PST is
#'   exploratory and PERT performs empirical outcome permutation.
#' @param cep_elbow Which detected CEP elbow defines the final panel: \code{"middle"}
#'   (default), \code{"first"}, or \code{"last"}. The chosen elbow and
#'   resulting score cutoff are stored in the returned fit object.
#' @param kneedle_sensitivity numeric, an important parameter that determines how aggressive the elbow points on the curve to be called, smaller means more aggressive and may find more elbow points. Default `kneedle_sensitivity`=10 seems fine, but feel free to try other values. The selection of `kneedle_sensitivity` should be based on the shape of observed frequency curve. It is suggested to try larger sensitivity values first.
#' @param kneedle_auto_relax if TRUE, will reduce `kneedle_sensitivity` in case no elbow point is found with the set `kneedle_sensitivity`; only valid when `selection_method = "CEP"`.
#' @param kneedle_relax_factor a numeric value range in (0,1), which `kneedle_sensitivity` is multiplied by to reduce itself; only valid when `kneedle_auto_relax` set to TRUE.
#' @param kneedle_min_sensitivity a numeric value determines the minimal value that `kneedle_sensitivity` will be relaxed to; only valid when `kneedle_auto_relax` set to TRUE.
#' @param use_gpd whether to fit Generalized Pareto Distribution to the permutation results to accelerate the process. Only valid when `selection_method = "PERT"`.
#' @param gpd_method GPD fitting method. The default `"mle"` uses POT maximum
#'   likelihood; `"bounded_ad"` uses a bounded-tail Anderson--Darling fit with
#'   deterministic Brent optimization (only valid in PERT mode).
#' @param permutation_replicates Target number of valid outcome permutations for empirical calibration or PERT.
#' @param gpd_min_exceedances Minimum positive threshold exceedances required
#'   before GPD tail fitting; smaller tails use the empirical P-value.
#' @param gpd_bootstrap_replicates Number of parametric-bootstrap replicates used to
#'   calibrate the GPD Anderson--Darling goodness-of-fit test.
#' @param max_permutation_replicates Maximum number of attempted outcome permutations used to reach the target valid count and validity-rate requirement.
#' @param permutation_batch_size PERT-only positive integer number of additional
#'   outcome permutations attempted per adaptive extension batch. It is not used
#'   by the optional CEP/PST empirical permutation calibration.
#' @param cores Positive integer number of worker processes. \code{cores=1}
#'   runs serially; values above one use fork-based parallelism where supported.
#'   Values above two are reduced to two to comply with CRAN policy. Windows
#'   falls back to one core.
#' @param seed Optional integer seed controlling bootstrap index generation and
#'   the main reproducibility path. If NULL, the caller's RNG state is used.
#' @param verbose Logical. Show fitting stages and progress bars for bootstrap fits and permutations (default TRUE). Parallel bootstrap bars show progress per worker. Set FALSE to silence progress messages.
#' @param cv_group optional vector of group identifiers, one per sample. When
#'   supplied, all samples from the same group are assigned to the same CV
#'   fold; classification and survival folds remain approximately stratified.
#' @param foldid Optional positive integer CV-fold label for each original
#'   sample.  When supplied, its labels are reused for global tuning and mapped
#'   to each bootstrap bag; OmicsBag does not generate replacement folds.
#' @param nfolds Integer > 2 used when the learner declares
#'   \code{internal_cv=TRUE}. The reference glmnet learner uses these folds for
#'   \code{cv.glmnet}; learners with \code{internal_cv=FALSE} receive no fold ID.
#' @param plot Plot scope: \code{"none"} (default) disables plots,
#'   \code{"selected"} plots the non-zero/returned feature panel, and
#'   \code{"all"} appends zero-score candidate features to the final
#'   frequency plot. Plotting requires the optional \pkg{ggplot2} package.
#' @param plot_file Optional full path for the final frequency PDF. When NULL,
#'   plots are printed to the active graphics device. When supplied, CEP/PST
#'   auxiliary PDFs are saved in the same directory.
#' @param filter_method the filter method applied to input matrix; default is
#'   `none` (no outcome-dependent pre-filter). Specific supported methods are
#'   "pearson", "spearman", "kendall" from \code{\link{cor.test}}, and
#'   "cox" from \code{\link[survival]{coxph}}. For Cox outcomes, only
#'   `filter_method = "cox"` is allowed; correlation filtering would discard
#'   censored observations. Correlation and Cox reports rank features by
#'   adjusted P-value ascending, then absolute effect size descending; invalid
#'   P-values are excluded from ranking and cutoffs.
#' @param filter_threshold_method the method determines the threshold of importance in filters. Supported methods are "fdr" and "rank". Default is "rank"; rank mode retains a proportion of the original input features.
#' @param filter_fdr_cutoff if `filter_threshold_method` is "fdr", use `filter_fdr_cutoff` as the (adjusted) cut-off p-value. Default is 0.05.
#' @param filter_rank_fraction if `filter_threshold_method` is "rank", retain the corresponding proportion of the original input features, rounded up with `ceiling()`. Default is 0.05.
#' @param filter_min_features minimum important variables selected by filters. Useful when building a multi-feature cox model since cox model can only be built on limited variables. Default is -Inf (not applied).
#' @param filter_max_features maximum important variables selected by filters. Useful when building a multi-feature cox model since cox model can only be built on limited variables. Default is Inf (not applied).
#' @param filter_cox_ties Cox tie handling for the optional Cox pre-filter; one of \code{"efron"} or \code{"breslow"}.
#' @param aggregation character, feature-score aggregation: "frequency" for
#'   equal bootstrap voting, "oob" for OOB-performance-weighted voting, or
#'   "both" to return both branches from one shared OOB-capable bootstrap
#'   ensemble. If all OOB weights are zero, the requested OOB branch falls back
#'   to Frequency aggregation with a warning and records the reason in
#'   \code{settings}; for \code{aggregation = "both"}, the usable result is
#'   in \code{fit$frequency} and \code{fit$oob} is \code{NULL}.
#' @param oob_weight_strategy character, transformation applied to raw OOB
#'   performance scores when \code{aggregation = "oob"} or \code{"both"}.
#'   The reference/default \code{"raw"} keeps the original non-negative OOB
#'   scores; \code{"rank"} uses ranks of positive OOB scores and
#'   \code{"shrink"} shrinks OOB weights toward equal voting. Invalid bags
#'   retain zero weight.
#' @param oob_score_metric character, OOB predictive-skill metric used for
#'   binomial outcomes. \code{"auc"} uses skill above chance and
#'   \code{"brier"} uses Brier skill relative to the in-bag prevalence null
#'   model. Other families use their family-specific predictive skills.
#' @param oob_multiclass_metric character, OOB score used for multinomial
#'   outcomes. \code{"logloss"} (default) compares multiclass log loss with
#'   an in-bag class-prevalence null model; \code{"brier"} uses the
#'   multiclass Brier score and \code{"accuracy"} uses accuracy above the
#'   majority-class baseline.
#' @param oob_gamma numeric tuning parameter for \code{"shrink"}. Values near
#'   0 approximate equal valid-bag voting; values near 1 give more influence to
#'   OOB performance. The conservative default is 0.25 because predictive OOB
#'   quality need not identify the exact causal feature inside a correlated block.
#' @param oob_weight_bounds Two positive bounds applied to transformed OOB bag
#'   weights under \code{oob_weight_strategy="shrink"}. The conservative
#'   default \code{c(0.75, 1.25)} prevents a few high-scoring bags from
#'   dominating feature votes while retaining quality information.
#' @param oob_min_class integer, minimum number of positive and negative OOB
#'   samples required before a binomial or multinomial bag receives a performance score.
#' @param oob_min_event integer, minimum number of observed events required
#'   before a Cox OOB bag receives a C-index score. Default is 5.
#' @param runtime_check character, action for large permutation
#'   workloads. \code{"warn"} (default) reports an approximate workload and
#'   \code{"none"} suppresses the workload message.
#' @param gpd_warning_mode character, warning behavior for PERT/GPD
#'   tail fitting. \code{"summary"} (default) aggregates fallback warnings
#'   across features, \code{"individual"} emits one warning per fallback,
#'   and \code{"none"} suppresses fallback warnings while retaining diagnostics.
#' @param prior_features Optional character vector of user-prioritized feature or gene
#'   identifiers. Each entry receives the uniform soft boost specified by
#'   \code{prior_feature_weight}; all other model features remain neutral at one.
#'   Entries first match exact feature names and then exact suffixes after the last
#'   \code{"::"}, so a gene such as \code{"TP53"} can match integrated
#'   features such as \code{"RNA::TP53"} and \code{"PROT::TP53"}. All
#'   supplied entries must map to at least one model feature. Cannot be combined
#'   with \code{prior_weights} or a network prior (\code{network_prior="auto"}, \code{"custom"}, or \code{"manual"}).
#' @param prior_feature_weight One finite number in [1, 2], default 1.25. Uniform
#'   prior support assigned to features matched by \code{prior_features}. The
#'   value is bounded again by \code{final_prior_bounds}.
#' @param prior_weights Optional named or full-length numeric vector of explicit
#'   per-feature strictly positive prior weights for advanced users. Higher values
#'   are converted to smaller feature penalty factors. Cannot be combined with
#'   \code{prior_features} or a network prior (\code{network_prior="auto"}, \code{"custom"}, or \code{"manual"}).
#' @param omics_groups Character/factor vector or NULL (default). Optional
#'   omics block assignment for each eligible candidate feature, such as
#'   \code{"RNA"}, \code{"METH"}, or \code{"PROT"}. It is required when
#'   \code{size_prior="stabilized"} or \code{size_prior="custom"}, and is
#'   also used to split an integrated matrix into assay-specific blocks when a
#'   network prior is active. May be
#'   named by feature; if named, it is aligned to the assay feature names.
#' @param size_prior Omics-block weighting mode: \code{"none"} (default),
#'   \code{"stabilized"}, or \code{"custom"}. \code{"stabilized"} computes
#'   weights from the actual eligible candidate-feature counts; \code{"custom"}
#'   uses the user-supplied \code{omics_weights}. The three modes are mutually
#'   exclusive.
#' @param size_gamma Stabilized size-correction strength in [0,1], default
#'   \code{0.25}. Used only when \code{size_prior="stabilized"}. For block
#'   \eqn{g}, with \eqn{p_g} eligible features,
#'   \deqn{r_g=p_g^{-1/2}/mean_h(p_h^{-1/2}),}
#'   \deqn{w_g=1+size_gamma(r_g-1).}
#'   The default is deliberately conservative.
#' @param omics_weights Named numeric vector used only when
#'   \code{size_prior="custom"}. Supply exactly one finite strictly positive
#'   value for each group in \code{omics_groups}. Values are normalized to
#'   block mean one before expansion to feature-level prior weights, preserving
#'   their relative ratios.
#' @param network_prior \code{"none"} (default), \code{"auto"}, \code{"custom"}, or \code{"manual"}. Automatic
#'   network prior uses fixed assay-aware defaults and published source-specific
#'   evidence scores before a common bounded rank-to-prior transform. Defaults:
#'   RNA = STRING + Reactome; protein/RPPA = STRING + SIGNOR + Reactome;
#'   phosphoprotein = SIGNOR + STRING; miRNA requires a user-supplied TargetScan
#'   snapshot in manual mode; methylation = STRING + Reactome only with
#'   feature-to-gene mapping; CNV/mutation = STRING + Reactome; metabolomics = none. Disease-specific Hetionet
#'   DWPC is opt-in only when \code{hetionet_disease_id} is supplied. It is
#'   mutually exclusive with \code{prior_features} and \code{prior_weights},
#'   but may be combined with \code{size_prior="stabilized"} or
#'   \code{size_prior="custom"}.
#' @param omics_type Optional omics-type specification used by network-prior
#'   source selection and validation.
#' @param network_snapshots Optional local snapshot configuration for built-in
#'   network-prior sources. NULL discovers packaged human snapshots when they
#'   are present; explicit named directories override only those sources. This
#'   allows manual mode to combine packaged sources with a local snapshot.
#' @param network_sources Manual network source selection. Used only when
#'   \code{network_prior="manual"}; omitted source paths can still be
#'   discovered from \code{OmicsBagNetworkData}.
#' @param network_source_weights Named manual source weights, required when
#'   \code{network_prior="manual"}; values are normalized within each block.
#' @param feature_mapping Optional standardized mapping data.frame or TSV/TXT/CSV/JSON/JSONL path
#'   with columns feature_id, omics_type, target_id and optional target_id_type. Explicit target_id_type is recommended for user-supplied mappings.
#'   Built-in human annotation is used for features not explicitly supplied.
#' @param annotation_bundle Optional OmicsBag annotation-bundle directory or a
#'   loaded object from \code{load_annotation_bundle()}. NULL uses the bundled
#'   human annotation.
#' @param custom_sources Optional named list of user prior sources created by
#'   \code{omicsbag_custom_source()}. Use \code{network_prior="custom"} for
#'   automatic evidence-class combination, or \code{"manual"} for explicit weights.
#' @param hetionet_disease_id Optional exact Hetionet Disease node ID. Hetionet
#'   is skipped unless this is supplied; when supplied, DWPC scoring is used.
#' @param network_options Optional named source-specific option list.
#' @param network_min_coverage Minimum feature coverage required for a network
#'   source to be retained. Default 0.05.
#' @param network_strength Non-negative strength used to convert network evidence
#'   to bounded feature-prior weights. Default 0.25.
#' @param network_source_error_action Source failure policy: \code{"warn_exclude"}
#'   (default) or \code{"error"}.
#' @param keep_bootstrap_indices logical; retain bootstrap sample indices in
#'   the returned object. Default FALSE; set TRUE for auditability or outcome
#'   permutation reuse.
#' @param bootstrap_indices Optional list of bootstrap sample-index vectors.
#'   It must have one vector per replicate, each with the effective in-bag
#'   sample size and values in the original sample range.  This enables paired
#'   comparisons without changing the bootstrap draw.
#' @param keep_bootstrap_models Logical; retain native fitted learner objects
#'   in \code{bootstrap$models}. Defaults to FALSE to limit memory use and is
#'   independent of \code{keep_bootstrap_diagnostics}.
#' @param keep_bootstrap_diagnostics logical; retain per-bootstrap selection
#'   lists in the returned object. Default FALSE; \code{bootstrap$summary} is
#'   always retained.
#' @param include_zero_features logical; include candidate features with zero
#'   observed selections in the public result table. Default FALSE preserves
#'   the compact result; TRUE returns the complete candidate universe for
#'   auditing and downstream calibration.
#'
#' @return An object of class \code{omicsbag_fit}. The top-level fields are:
#'   \code{results}, the per-feature result table; \code{scores}, containing
#'   feature-level frequency/weighted scores; \code{bootstrap}, containing the
#'   always-retained per-bootstrap summary plus optional diagnostics, models,
#'   indices, and fold assignments; \code{tuning}, containing
#'   learner-tuning diagnostics; \code{inference}, containing optional
#'   retained permutation scores; \code{status}, containing explicit performance
#'   and inference interpretation flags; \code{penalty_factor}; optional
#'   \code{network_prior} diagnostics; and \code{settings}. Within
#'   \code{results}, \code{frequency}, \code{score}, and \code{score_type}
#'   distinguish ordinary frequency from OOB-weighted selection scores. Named
#'   raw and weighted score vectors are available once under \code{scores}.
#'
#' @seealso \code{\link{omicsbag_learner}}, \code{\link{omicsbag_glmnet}},
#'   \code{\link{integrate_omics_data}}, \code{\link{network_preflight}},
#'   \code{\link[glmnet]{glmnet}}, and \code{\link[glmnet]{cv.glmnet}}.
#'
#'
#' @examples
#' data("ExpressionData")
#' set.seed(19084)
#'
#' # binomial
#' OmicsBag(ExpressionData, "label", bootstrap_replicates=1, family="binomial",
#'             selection_method="PST", plot = "none")
#'
#' \dontrun{
#' # gaussian
#' OmicsBag(ExpressionData, "y", bootstrap_replicates=2, family="gaussian",
#'             selection_method="PST", plot = "none")
#' OmicsBag(ExpressionData, "y", bootstrap_replicates=2, family="gaussian",
#'             selection_method="CEP", plot = "none")
#'
#'
#' # cox
#' OmicsBag(ExpressionData, c("time","status"), bootstrap_replicates=2,
#'             family="cox", selection_method="PST", plot = "none")
#' OmicsBag(ExpressionData, c("time","status"), bootstrap_replicates=2, family="cox",
#'             selection_method="CEP", plot = "none")
#'
#'
#'
#' # mgaussian
#' OmicsBag(ExpressionData, c("multi.label.D_1","multi.label.D_2"), bootstrap_replicates=2,
#'             family="mgaussian", selection_method="PST", plot = "none")
#' OmicsBag(ExpressionData, c("multi.label.D_1","multi.label.D_2"), bootstrap_replicates=2,
#'             family="mgaussian", selection_method="CEP", plot = "none")
#'
#' # poisson
#' OmicsBag(ExpressionData, "pois", bootstrap_replicates=10, family="poisson",
#'             selection_method="PST", plot = "none")
#' OmicsBag(ExpressionData, "pois", bootstrap_replicates=2, family="poisson",
#'             selection_method="CEP", plot = "none")
#'
#' # Fork-based parallel processing is enabled by cores > 1 on supported
#' # platforms. Windows automatically falls back to one core.
#' OmicsBag(ExpressionData, "label", bootstrap_replicates=1000, family="binomial",
#'             selection_method="PST", plot = "none", cores=2)
#' }
#'
#' @rdname OmicsBag
#' @name OmicsBag
#' @usage NULL
.OmicsBag_single <- function(data, outcome,
                        family=c("gaussian","binomial","poisson","multinomial","cox","mgaussian"),
                        learner="glmnet",
                        bootstrap_replicates=1000,
                        selection_method=c("CEP", "PST", "PERT"),
                        aggregation=c("frequency", "oob"),
                        cores=1,seed=NULL,
                        bootstrap_replace=TRUE,bootstrap_sample_ratio=1,
                        bootstrap_indices=NULL,
                        covariates=NULL,
                        cep_elbow=c("middle", "first", "last"),
                        kneedle_sensitivity=10,kneedle_auto_relax=TRUE,kneedle_relax_factor=0.5,kneedle_min_sensitivity=0.1,
                        use_gpd=FALSE, gpd_method="mle",permutation_replicates=1000,max_permutation_replicates=2000,permutation_batch_size=100,
                        gpd_min_exceedances=20L,gpd_bootstrap_replicates=200L,
                        verbose=TRUE,
                        nfolds=4,cv_group=NULL,foldid=NULL,
                        plot=c("none", "selected", "all"),plot_file=NULL,
                        filter_method="none",
                        filter_threshold_method="rank",
                        filter_fdr_cutoff=0.05,
                        filter_rank_fraction=0.05,
                        filter_min_features=-Inf,
                        filter_max_features=Inf,
                        filter_cox_ties="efron",
                        oob_weight_strategy=c("raw", "rank", "shrink"),
                        oob_score_metric=c("auc", "brier"),
                        oob_multiclass_metric=c("logloss", "brier", "accuracy"),
                        oob_gamma=0.25,
                        oob_weight_bounds=c(0.75, 1.25),
                        oob_min_class=5,
                        oob_min_event=5,
                        permutation=FALSE,
                        keep_permutation_scores=FALSE,
                        runtime_check=c("warn", "none"),
                        gpd_warning_mode=c("summary", "individual", "none"),
                        prior_features=NULL,
                        prior_feature_weight=1.25,
                        prior_weights=NULL,
                         omics_groups=NULL,
                         size_prior=c("none", "stabilized", "custom"),
                         size_gamma=0.25,
                         omics_weights=NULL,
                        keep_bootstrap_indices=FALSE,
                        keep_bootstrap_models=FALSE,
                        keep_bootstrap_diagnostics=FALSE,
                        include_zero_features=FALSE,
                        positive_class=NULL,
                        cox_event=1,
                        final_prior_bounds=c(0.5, 2),
                        min_bootstrap_fit_rate=0.5,
                        min_valid_permutation_rate=0.5,
                        network_prior=c("none", "auto", "custom", "manual"),
                        omics_type=NULL,
                        network_snapshots=NULL,
                        network_sources=NULL,
                        network_source_weights=NULL,
                        feature_mapping=NULL,
                        annotation_bundle=NULL,
                        custom_sources=NULL,
                        hetionet_disease_id=NULL,
                        network_options=NULL,
                        network_min_coverage=0.05,
                        network_strength=0.25,
                        network_source_error_action=c("warn_exclude", "error")
) {
  network_config_supplied <- any(c(
    !missing(omics_type), !missing(network_snapshots), !missing(network_sources),
    !missing(network_source_weights),
    !missing(feature_mapping), !missing(annotation_bundle), !missing(custom_sources),
    !missing(hetionet_disease_id),
    !missing(network_options), !missing(network_min_coverage),
    !missing(network_strength), !missing(network_source_error_action)
  ))
  if (!methods::is(data, "SummarizedExperiment")) {
    stop("data must be a SummarizedExperiment object", call. = FALSE)
  }
  if (!is.null(colnames(data))) {
    .validate_omicsbag_sample_names(colnames(data), "Sample IDs")
  }
  if (!is.logical(verbose) || length(verbose) != 1L || is.na(verbose)) {
    stop("verbose must be TRUE or FALSE.", call. = FALSE)
  }
  inform <- function(...) {
    if (isTRUE(verbose)) message(...)
    invisible(NULL)
  }
  progress <- function(label, done, total, detail = "") {
    fraction <- min(1, done / total)
    filled <- floor(20 * fraction)
    inform(sprintf("%s [%s%s] %3.0f%% (%d/%d)%s", label,
                   strrep("=", filled), strrep(" ", 20L - filled),
                   100 * fraction, done, total, detail))
  }
  family <- match.arg(family)
  size_prior_resolved <- .omicsbag_resolve_size_prior(
    size_prior = size_prior,
    size_gamma = size_gamma,
    size_gamma_supplied = !missing(size_gamma),
    omics_weights = omics_weights
  )
  size_prior <- size_prior_resolved$mode
  size_gamma <- size_prior_resolved$gamma
  learner <- .resolve_omicsbag_learner(learner)
  .check_omicsbag_learner_packages(learner)
  learner_control <- learner$control
  learner_id <- learner$id
  is_glmnet_learner <- inherits(learner, "omicsbag_glmnet_learner")
  learner_capabilities <- learner$capabilities
  if (!family %in% learner_capabilities$families) {
    stop(
      "Learner '", learner_id, "' does not support family='", family, "'.",
      call. = FALSE
    )
  }
  if (isTRUE(is_glmnet_learner)) {
    alpha <- learner_control$alpha
    lambda_type <- learner_control$lambda_type
    glmnet_cox_ties <- learner_control$cox_ties
    alpha_grid <- learner_control$alpha_grid
    alpha_selection <- learner_control$alpha_selection
    alpha_stability_replicates <- learner_control$alpha_stability_replicates
    alpha_stability_top_k <- learner_control$alpha_stability_top_k
    alpha_stability_min_valid_rate <- learner_control$alpha_stability_min_valid_rate
  } else {
    alpha <- NULL
    lambda_type <- NULL
    glmnet_cox_ties <- NULL
    alpha_grid <- NULL
    alpha_selection <- NULL
    alpha_stability_replicates <- NULL
    alpha_stability_top_k <- NULL
    alpha_stability_min_valid_rate <- NULL
  }
  network_prior <- match.arg(network_prior)
  if (network_prior %in% c("auto", "custom", "manual")) {
    # Explicit mapping/snapshot configuration is a user assertion about the
    # source contract. Fail early by default instead of silently dropping the
    # only usable source. Automatic discovery retains warning-based exclusion
    # unless the caller explicitly opts into "error".
    if (missing(network_source_error_action)) {
      explicit_network_inputs <- any(c(
        !missing(network_snapshots), !missing(feature_mapping),
        !missing(annotation_bundle), !missing(network_sources),
        !missing(network_source_weights), !missing(network_options)
      ))
      network_source_error_action <- if (explicit_network_inputs) "error" else "warn_exclude"
    } else {
      network_source_error_action <- match.arg(network_source_error_action)
    }
    if (!is.null(prior_features) || !is.null(prior_weights)) {
      stop(
        "network_prior='", network_prior,
        "' cannot be combined with prior_features or prior_weights. ",
        "Choose either a network prior or a user-defined feature prior to avoid ",
        "double counting biological knowledge.", call. = FALSE
      )
    }
    if (network_prior == "auto") {
      if (!is.null(network_sources) || !is.null(network_source_weights) ||
          !is.null(custom_sources)) {
        stop(
          "network_prior='auto' uses the fixed built-in network profile. ",
          "Use network_prior='custom' for custom_sources or 'manual' for explicit source weights.",
          call. = FALSE
        )
      }
    } else if (network_prior == "custom") {
      if (is.null(custom_sources) || !length(custom_sources)) {
        stop("network_prior='custom' requires custom_sources.", call. = FALSE)
      }
      if (!is.null(network_sources) || !is.null(network_source_weights)) {
        stop("network_prior='custom' automatically combines applicable custom_sources; ",
             "use network_prior='manual' for explicit source selection/weights.", call. = FALSE)
      }
    } else {
      if (is.null(network_sources)) {
        stop("network_prior='manual' requires network_sources.", call. = FALSE)
      }
      if (is.null(network_source_weights)) {
        stop("network_prior='manual' requires network_source_weights.", call. = FALSE)
      }
    }
  } else {
    if (isTRUE(network_config_supplied)) {
      stop(
        "Network-specific arguments were supplied while network_prior='none'. ",
        "Set network_prior='auto', 'custom', or 'manual', or remove the network configuration.",
        call. = FALSE
      )
    }
    network_source_error_action <- "warn_exclude"
  }
  prior_active <- !is.null(prior_features) || !is.null(prior_weights) ||
    size_prior %in% c("stabilized", "custom") ||
    network_prior %in% c("auto", "custom", "manual")
  if (prior_active) {
    if (!is.numeric(final_prior_bounds) || length(final_prior_bounds) != 2L ||
        any(!is.finite(final_prior_bounds)) || final_prior_bounds[1L] <= 0 ||
        final_prior_bounds[1L] >= 1 || final_prior_bounds[2L] <= 1 ||
        final_prior_bounds[2L] <= final_prior_bounds[1L]) {
      stop("final_prior_bounds must satisfy 0 < lower < 1 < upper.", call. = FALSE)
    }
    final_prior_lower <- final_prior_bounds[1L]
    final_prior_upper <- final_prior_bounds[2L]
  } else {
    # Inactive prior settings must not constrain a run that does not use priors.
    final_prior_lower <- 0.5
    final_prior_upper <- 2
  }
  if (!is.numeric(min_bootstrap_fit_rate) || length(min_bootstrap_fit_rate) != 1L ||
      !is.finite(min_bootstrap_fit_rate) || min_bootstrap_fit_rate <= 0 ||
      min_bootstrap_fit_rate > 1) {
    stop("min_bootstrap_fit_rate must be one number in (0, 1].", call. = FALSE)
  }
  selection_method <- match.arg(
    selection_method, c("CEP", "PST", "PERT")
  )
  selection_method_requested <- selection_method
  cutoff_fallback_used <- FALSE
  cutoff_fallback_method <- NULL
  cutoff_fallback_reason <- NULL
  if (selection_method == "CEP") {
    cep_elbow <- match.arg(cep_elbow, c("middle", "first", "last"))
  } else {
    cep_elbow <- NULL
  }
  plot <- match.arg(plot)
  if (plot != "none" && !requireNamespace("ggplot2", quietly = TRUE)) {
    stop(
      "Plotting requires the optional package 'ggplot2'. ",
      "Install it with install.packages('ggplot2') or use plot = 'none'.",
      call. = FALSE
    )
  }
  if (plot != "none" && !is.null(plot_file) &&
      (!is.character(plot_file) || length(plot_file) != 1L ||
       is.na(plot_file) || !nzchar(plot_file))) {
    stop("plot_file must be NULL or one non-empty file path", call. = FALSE)
  }
  if (plot == "none") plot_file <- NULL
  aggregation_requested <- match.arg(aggregation, c("frequency", "oob"))
  aggregation <- aggregation_requested
  if (aggregation == "oob") {
    oob_weight_strategy <- match.arg(oob_weight_strategy)
    oob_score_metric <- match.arg(oob_score_metric)
    oob_multiclass_metric <- match.arg(oob_multiclass_metric)
  } else {
    oob_weight_strategy <- "shrink"
    oob_score_metric <- "auc"
    oob_multiclass_metric <- "logloss"
  }
  if (!is.logical(permutation) || length(permutation) != 1L || is.na(permutation)) {
    stop("permutation must be TRUE or FALSE.", call. = FALSE)
  }
  if (selection_method == "PERT" && isTRUE(permutation)) {
    warning(
      "selection_method='PERT' already performs outcome permutation internally; ",
      "the additional permutation=TRUE flag is ignored.", call. = FALSE
    )
  }
  permutation_calibration <- isTRUE(permutation) && selection_method != "PERT"
  empirical_inference_active <- selection_method == "PERT" || permutation_calibration
  if (isTRUE(empirical_inference_active)) {
    if (!is.numeric(min_valid_permutation_rate) ||
        length(min_valid_permutation_rate) != 1L ||
        !is.finite(min_valid_permutation_rate) ||
        min_valid_permutation_rate <= 0 || min_valid_permutation_rate > 1) {
      stop("min_valid_permutation_rate must be one number in (0, 1].",
           call. = FALSE)
    }
  } else {
    min_valid_permutation_rate <- NA_real_
  }
  runtime_check <- if (isTRUE(empirical_inference_active)) match.arg(runtime_check) else "none"
  gpd_warning_mode <- if (selection_method == "PERT" && isTRUE(use_gpd)) {
    match.arg(gpd_warning_mode)
  } else {
    "none"
  }
  if (is.null(prior_features) && !missing(prior_feature_weight)) {
    stop("prior_feature_weight was supplied but prior_features is NULL.", call. = FALSE)
  }
  if (!is.null(prior_features) && !is.null(prior_weights)) {
    stop("Supply either prior_features or prior_weights, not both.", call. = FALSE)
  }
  if (!is.null(prior_features)) {
    if (!is.character(prior_features) || !length(prior_features) ||
        anyNA(prior_features) || any(!nzchar(prior_features))) {
      stop("prior_features must be a non-empty character vector of feature/gene identifiers.",
           call. = FALSE)
    }
    prior_features <- unique(prior_features)
    if (!is.numeric(prior_feature_weight) || length(prior_feature_weight) != 1L ||
        !is.finite(prior_feature_weight) || prior_feature_weight < 1 ||
        prior_feature_weight > 2) {
      stop("prior_feature_weight must be one finite number in [1, 2].", call. = FALSE)
    }
    if (prior_feature_weight > final_prior_upper) {
      stop(
        "prior_feature_weight cannot exceed the upper final_prior_bounds value (",
        final_prior_upper, ").", call. = FALSE
      )
    }
  }
  prior_sources <- c(
    if (network_prior == "auto") "auto_network" else if (network_prior == "custom") "custom_biological_source" else if (network_prior == "manual") "manual_network" else character(),
    if (!is.null(prior_features)) "user_feature_set" else character(),
    if (!is.null(prior_weights)) "user_weights" else character(),
    if (size_prior == "stabilized") "omics_size" else character(),
    if (size_prior == "custom") "omics_custom" else character()
  )
  prior_input_type <- if (!length(prior_sources)) {
    "none"
  } else if (length(prior_sources) == 1L) {
    prior_sources[[1L]]
  } else {
    "combined"
  }
  if ((!is.null(prior_features) || !is.null(prior_weights) ||
       size_prior %in% c("stabilized", "custom") ||
       network_prior %in% c("auto", "custom", "manual")) &&
      !isTRUE(learner_capabilities$feature_prior)) {
    stop(
      "Learner '", learner_id,
      "' does not declare feature_prior=TRUE; biological/omics priors cannot be used.",
      call. = FALSE
    )
  }
  if (!is.null(covariates) &&
      !isTRUE(learner_capabilities$unpenalized_covariates)) {
    stop(
      "Learner '", learner_id,
      "' does not declare unpenalized_covariates=TRUE.",
      call. = FALSE
    )
  }
  filter_method <- match.arg(
    filter_method, c("none", "auto", "pearson", "spearman", "kendall", "cox")
  )
  if (filter_method != "none") {
    filter_threshold_method <- match.arg(
      filter_threshold_method, c("fdr", "rank")
    )
    if (!is.numeric(filter_fdr_cutoff) || length(filter_fdr_cutoff) != 1L ||
        !is.finite(filter_fdr_cutoff) || filter_fdr_cutoff < 0 || filter_fdr_cutoff > 1 ||
        !is.numeric(filter_rank_fraction) || length(filter_rank_fraction) != 1L ||
        !is.finite(filter_rank_fraction) || filter_rank_fraction <= 0 ||
        filter_rank_fraction > 1) {
      stop("filter_fdr_cutoff must be in [0,1] and filter_rank_fraction in (0,1]")
    }
    valid_filter_limit <- function(x, allow_infinite, sign) {
      is.numeric(x) && length(x) == 1L && !is.na(x) &&
        ((allow_infinite && identical(x, sign * Inf)) ||
         (is.finite(x) && x >= 0 && x == as.integer(x)))
    }
    if (!valid_filter_limit(filter_min_features, TRUE, -1)) {
      stop("filter_min_features must be -Inf or a non-negative integer.",
           call. = FALSE)
    }
    if (!valid_filter_limit(filter_max_features, TRUE, 1)) {
      stop("filter_max_features must be Inf or a non-negative integer.",
           call. = FALSE)
    }
    if (filter_min_features > filter_max_features) {
      stop("filter_min_features cannot exceed filter_max_features.",
           call. = FALSE)
    }
  } else {
    filter_threshold_method <- "rank"
  }
  if (filter_method == "cox" && family != "cox") {
    stop("filter_method='cox' requires family='cox'")
  }
  if (family == "cox" && filter_method %in% c("cox", "auto")) {
    filter_cox_ties <- match.arg(filter_cox_ties, c("efron", "breslow"))
  } else {
    filter_cox_ties <- NULL
  }
  if (family == "cox" && isTRUE(is_glmnet_learner)) {
    glmnet_cox_ties <- match.arg(glmnet_cox_ties, c("efron", "breslow"))
  }
  if (family != "cox" && !identical(cox_event, 1)) {
    stop("cox_event is available only when family='cox'", call. = FALSE)
  }
  bootstrap_replicates <- .validate_omicsbag_integer(bootstrap_replicates, "bootstrap_replicates")
  nfolds_requested <- if (isTRUE(learner_capabilities$internal_cv)) nfolds else NULL
  nfolds <- if (isTRUE(learner_capabilities$internal_cv)) {
    .validate_omicsbag_integer(nfolds, "nfolds", minimum = 3L)
  } else {
    NULL
  }
  if (!isTRUE(learner_capabilities$internal_cv) && !is.null(foldid)) {
    stop("foldid is available only for learners with internal_cv = TRUE.",
         call. = FALSE)
  }
  if (!is.logical(bootstrap_replace) || length(bootstrap_replace) != 1L ||
      is.na(bootstrap_replace)) {
    stop("bootstrap_replace must be TRUE or FALSE")
  }
  active_logicals <- list()
  if (selection_method == "PERT") active_logicals$use_gpd <- use_gpd
  if (selection_method == "CEP") active_logicals$kneedle_auto_relax <- kneedle_auto_relax
  if (length(active_logicals) &&
      (any(!vapply(active_logicals, is.logical, logical(1))) ||
       any(vapply(active_logicals, length, integer(1)) != 1L) ||
       any(vapply(active_logicals, is.na, logical(1))))) {
    stop(
      "Active logical options for PERT/CEP must each be TRUE or FALSE",
      call. = FALSE
    )
  }
  cores_requested <- .validate_omicsbag_integer(cores, "cores")
  cores <- cores_requested
  if (cores > 2L) {
    warning("OmicsBag limits cores to 2 to comply with CRAN policy.",
            call. = FALSE)
    cores <- 2L
  }
  if (cores > 1L && identical(.Platform$OS.type, "windows")) {
    warning(
      "Fork-based parallelism is unavailable on Windows; falling back to cores=1.",
      call. = FALSE
    )
    cores <- 1L
  }
  use_parallel <- cores > 1L
  if (!is.numeric(bootstrap_sample_ratio) || length(bootstrap_sample_ratio) != 1L ||
      !is.finite(bootstrap_sample_ratio) || bootstrap_sample_ratio <= 0) {
    stop("bootstrap_sample_ratio must be one finite positive number")
  }
  if (selection_method == "PERT" && isTRUE(use_gpd)) {
    if (!is.character(gpd_method) || length(gpd_method) != 1L ||
        is.na(gpd_method) || !gpd_method %in% c("mle", "bounded_ad")) {
      stop("gpd_method must be 'mle' or 'bounded_ad'")
    }
    if (!is.numeric(gpd_min_exceedances) || length(gpd_min_exceedances) != 1L ||
        !is.finite(gpd_min_exceedances) || gpd_min_exceedances < 2 ||
        gpd_min_exceedances != as.integer(gpd_min_exceedances)) {
      stop("gpd_min_exceedances must be an integer of at least 2.")
    }
    if (!is.numeric(gpd_bootstrap_replicates) ||
        length(gpd_bootstrap_replicates) != 1L ||
        !is.finite(gpd_bootstrap_replicates) ||
        gpd_bootstrap_replicates < 100 ||
        gpd_bootstrap_replicates != as.integer(gpd_bootstrap_replicates)) {
      stop("gpd_bootstrap_replicates must be an integer of at least 100.")
    }
    warning(
      "GPD acceleration for discrete PERT selection scores is experimental; ",
      "the returned settings report its actual use/fallback rate. Empirical ",
      "outcome permutation remains the primary inference path.",
      call. = FALSE
    )
    if (identical(gpd_method, "mle")) .require_pot()
  }
  seed <- .validate_omicsbag_seed(seed)
  if (!is.logical(keep_bootstrap_indices) || length(keep_bootstrap_indices) != 1L ||
      is.na(keep_bootstrap_indices) || !is.logical(keep_bootstrap_models) ||
      length(keep_bootstrap_models) != 1L || is.na(keep_bootstrap_models)) {
    stop("keep_bootstrap_indices and keep_bootstrap_models must be TRUE or FALSE")
  }
  if (!is.logical(keep_permutation_scores) ||
      length(keep_permutation_scores) != 1L || is.na(keep_permutation_scores)) {
    stop("keep_permutation_scores must be TRUE or FALSE", call. = FALSE)
  }
  if (isTRUE(keep_permutation_scores) && !isTRUE(empirical_inference_active)) {
    stop(
      "keep_permutation_scores=TRUE requires PERT or permutation=TRUE.",
      call. = FALSE
    )
  }
  if (!is.logical(keep_bootstrap_diagnostics) ||
      length(keep_bootstrap_diagnostics) != 1L ||
      is.na(keep_bootstrap_diagnostics)) {
    stop("keep_bootstrap_diagnostics must be TRUE or FALSE", call. = FALSE)
  }
  if (!is.logical(include_zero_features) || length(include_zero_features) != 1L ||
      is.na(include_zero_features)) {
    stop("include_zero_features must be TRUE or FALSE", call. = FALSE)
  }
  if (!is.null(cv_group) && length(cv_group) != ncol(data)) {
    stop("cv_group must have one value per sample")
  }
  if (!is.null(cv_group) && !isTRUE(learner_capabilities$internal_cv)) {
    stop(
      "cv_group controls learner-internal CV folds, but learner '", learner_id,
      "' declares internal_cv=FALSE.", call. = FALSE
    )
  }
  if (!is.null(seed)) {
    .omicsbag_old_seed <- if (exists(".Random.seed", envir = .GlobalEnv,
                                     inherits = FALSE)) {
      get(".Random.seed", envir = .GlobalEnv, inherits = FALSE)
    } else NULL
    set.seed(as.integer(seed))
    on.exit({
      if (is.null(.omicsbag_old_seed)) {
        if (exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)) {
          rm(".Random.seed", envir = .GlobalEnv)
        }
      } else {
        assign(".Random.seed", .omicsbag_old_seed, envir = .GlobalEnv)
      }
    }, add = TRUE)
  }
  if (aggregation == "oob") {
    if (!is.numeric(oob_gamma) || length(oob_gamma) != 1L ||
        !is.finite(oob_gamma) || oob_gamma < 0 || oob_gamma > 1) {
      stop("oob_gamma must be one finite number in [0, 1]")
    }
    if (!is.numeric(oob_weight_bounds) || length(oob_weight_bounds) != 2L ||
        any(!is.finite(oob_weight_bounds)) || oob_weight_bounds[1L] <= 0 ||
        oob_weight_bounds[1L] > 1 || oob_weight_bounds[2L] < 1 ||
        oob_weight_bounds[2L] < oob_weight_bounds[1L]) {
      stop("oob_weight_bounds must satisfy 0 < lower <= 1 <= upper")
    }
    if (!is.numeric(oob_min_class) || length(oob_min_class) != 1L ||
        !is.finite(oob_min_class) || oob_min_class < 1 ||
        oob_min_class != as.integer(oob_min_class)) {
      stop("oob_min_class must be one positive integer")
    }
    if (!is.numeric(oob_min_event) || length(oob_min_event) != 1L ||
        !is.finite(oob_min_event) || oob_min_event < 1 ||
        oob_min_event != as.integer(oob_min_event)) {
      stop("oob_min_event must be one positive integer")
    }
  }
  if (aggregation == "frequency" &&
      selection_method == "PST") {
    warning(
      "frequency-PST P-values and adjusted values are exploratory selection ",
      "thresholds and are not formally FDR-calibrated for this high-dimensional ",
      "bagging procedure.", call. = FALSE
    )
  }
  if (aggregation == "oob" && selection_method == "PERT") {
    stop("OOB + PERT is not supported. PERT is defined for integer frequency votes only.",
         call. = FALSE)
  }
  if (selection_method == "PERT" &&
      filter_method != "none") {
    stop("PERT/permutation inference cannot be combined with an outcome-dependent filter; use filter_method='none'.")
  }
  if (aggregation == "oob" &&
      !isTRUE(learner_capabilities$oob_performance)) {
    stop(
      "Learner '", learner_id,
      "' does not declare oob_performance capability; use aggregation='frequency'.",
      call. = FALSE
    )
  }
  if (aggregation == "oob" && !bootstrap_replace) {
    stop("aggregation='oob' requires bootstrap_replace=TRUE.")
  }
  if (aggregation == "oob" && !is.null(cv_group)) {
    stop(
      "OOB performance weighting with cv_group requires group-wise bootstrap/OOB; ",
      "the current implementation only groups internal CV folds.",
      call. = FALSE
    )
  }
  if (!is.null(alpha_grid) && identical(alpha_selection, "stability.1se") &&
      !is.null(cv_group)) {
    stop(
      "stability.1se with cv_group requires group-wise stability bootstrap; ",
      "the current implementation only groups internal CV folds.",
      call. = FALSE
    )
  }
  if (aggregation == "oob" && !is.null(alpha_grid)) {
    stop(
      "OOB performance weighting requires fixed alpha; global alpha_grid tuning ",
      "would contaminate OOB scoring. Tune alpha within each in-bag sample if needed.",
      call. = FALSE
    )
  }
  if (selection_method == "PERT" &&
      !is.null(alpha_grid)) {
    stop("PERT/permutation inference with alpha_grid is disabled because alpha tuning is outcome-dependent.")
  }
  if (filter_method != "none" && !is.null(alpha_grid)) {
    stop(
      "Supervised filter_method cannot be combined with alpha_grid tuning. ",
      "Use a fixed learner alpha, or perform filter+alpha tuning inside an ",
      "external nested-validation workflow.", call. = FALSE
    )
  }
  if (filter_method != "none") {
    warning(
      "Supervised filtering is recomputed within each bootstrap in-bag sample. ",
      "Use outer/nested validation for predictive-performance claims.",
      call. = FALSE
    )
  }
  alpha_tuning <- NULL
  if (!is.character(outcome) || length(outcome) < 1L ||
      anyNA(outcome) || any(!nzchar(outcome)) ||
      anyDuplicated(outcome)) {
    stop("outcome must contain one or more unique non-empty column names", call. = FALSE)
  }
  available_outcomes <- colnames(SummarizedExperiment::colData(data))
  if (is.null(available_outcomes) || any(!outcome %in% available_outcomes)) {
    stop("outcome contains column name(s) not present in SummarizedExperiment::colData(data)", call. = FALSE)
  }
  mat <- .prepare_omicsbag_features(t(SummarizedExperiment::assay(data)))
  if (ncol(mat) < learner_capabilities$min_features) {
    stop(
      "Learner '", learner_id, "' requires at least ",
      learner_capabilities$min_features, " feature(s).", call. = FALSE
    )
  }
  out.mat <- SummarizedExperiment::colData(data)
  out.mat <- if (family == "cox") {
    out.mat[, outcome, drop = FALSE]
  } else {
    as.matrix(out.mat[, outcome])
  }
  # Encode outcomes before any family-specific reliability calculation.  In
  # particular, Cox status may be a character/factor in colData and must not
  # be passed through as.numeric() before .prepare_omicsbag_outcome().
  if (family != "cox" && is.null(colnames(out.mat))) {
    colnames(out.mat) <- paste0("D_", seq_len(ncol(out.mat)))
  }
  out.mat <- .prepare_omicsbag_outcome(
    out.mat, family, positive_class = positive_class,
    cox_event = if (family == "cox") cox_event else NULL
  )
  outcome_mapping <- attr(out.mat, "outcome_mapping")
  foldid <- .validate_omicsbag_foldid(
    foldid, n = nrow(mat), nfolds = nfolds, name = "foldid"
  )
  sample_count <- as.integer(round(bootstrap_sample_ratio * nrow(mat)))
  if (sample_count < 3L) {
    stop("bootstrap_sample_ratio produces fewer than three in-bag observations")
  }
  expected_oob <- nrow(mat) * (1 - 1 / nrow(mat))^sample_count
  if (aggregation == "oob") {
    expected_oob_required <- switch(
      family,
      binomial = 2 * as.integer(oob_min_class),
      multinomial = length(unique(as.vector(out.mat[, 1L]))) *
        as.integer(oob_min_class),
      cox = max(2, as.integer(oob_min_event) /
        max(mean(as.numeric(out.mat[, 2L])), .Machine$double.eps)),
      2
    )
    if (bootstrap_sample_ratio > 1) {
      warning(
        "bootstrap_sample_ratio > 1 is allowed but reduces the expected OOB sample to approximately ",
        round(expected_oob, 1), " observations; OOB reliability may be poor. Consider bootstrap_sample_ratio <= 1.",
        call. = FALSE
      )
    }
    if (expected_oob < expected_oob_required) {
      warning(
        "The expected OOB sample size (", round(expected_oob, 1),
        ") is below the family-specific OOB reliability target (",
        round(expected_oob_required, 1), ").",
        call. = FALSE
      )
    }
  }
  if (!bootstrap_replace && sample_count > nrow(mat)) {
    stop("bootstrap_sample_ratio cannot exceed 1 when bootstrap_replace=FALSE")
  }
  if (!bootstrap_replace && sample_count == nrow(mat)) {
    stop(
      "bootstrap_replace=FALSE with bootstrap_sample_ratio=1 produces identical full-data bags and is not a meaningful bagging design; use bootstrap_replace=TRUE or bootstrap_sample_ratio<1.",
      call. = FALSE
    )
  }
  if (selection_method != "PERT" && !missing(permutation_batch_size)) {
    stop(
      "permutation_batch_size is PERT-only and is not used by CEP/PST permutation calibration.",
      call. = FALSE
    )
  }
  if (isTRUE(empirical_inference_active)) {
    permutation_replicates <- .validate_omicsbag_integer(permutation_replicates, "permutation_replicates")
    max_permutation_replicates <- .validate_omicsbag_integer(max_permutation_replicates, "max_permutation_replicates")
    if (selection_method == "PERT") {
      permutation_batch_size <- .validate_omicsbag_integer(
        permutation_batch_size, "permutation_batch_size"
      )
    } else {
      permutation_batch_size <- NULL
    }
    if (max_permutation_replicates < permutation_replicates) {
      stop("max_permutation_replicates must be >= permutation_replicates")
    }
    if (selection_method == "PERT" && sample_count != nrow(mat)) {
      stop("PERT currently requires bootstrap_sample_ratio=1")
    }
  }
  if (!is.null(cv_group)) {
    sample_names <- colnames(data)
    if (is.null(sample_names)) sample_names <- rownames(mat)
    group_names <- names(cv_group)
    if (!is.null(group_names)) {
      sample_names <- .validate_omicsbag_sample_names(
        sample_names, "data sample names"
      )
      if (anyNA(group_names) || any(!nzchar(group_names)) ||
          anyDuplicated(group_names) || !setequal(group_names, sample_names)) {
        stop("Named cv_group entries must uniquely match data samples")
      }
      cv_group <- cv_group[sample_names]
    } else if (is.null(sample_names)) {
      stop("cv_group must be named when data has no sample names", call. = FALSE)
    }
    .validate_omicsbag_group_foldid(cv_group, foldid)
  }

  auxiliary_plot_path <- function(filename) {
    if (is.null(plot_file)) filename else file.path(dirname(plot_file), filename)
  }


  sts <- Sys.time()

  if (!is.null(covariates)){
    if (family != "cox") {
      stop("covariates is currently supported only for family='cox'")
    }
    if (permutation_calibration || selection_method == "PERT") {
      stop(
        "Outcome permutation with Cox covariates is not supported: ",
        "global shuffling breaks the covariate-outcome association. Use CEP or ",
        "a conditional/block permutation method.", call. = FALSE
      )
    }
    covariates <- .prepare_omicsbag_covariates(
      covariates, rownames(mat), nrow(mat), colnames(mat)
    )
  }

  # Retain enough assay features to satisfy the learner-declared minimum
  # design size after unpenalized adjustment covariates are appended.
  effective_filter_min_variables <- filter_min_features
  if (filter_method != "none") {
    covariate_count <- if (is.null(covariates)) 0L else ncol(covariates)
    required_assay_features <- max(
      1L, as.integer(learner_capabilities$min_features) - covariate_count
    )
    requested_min <- if (is.finite(filter_min_features)) {
      as.integer(filter_min_features)
    } else {
      0L
    }
    effective_filter_min_variables <- max(requested_min, required_assay_features)
    if (is.finite(filter_max_features) &&
        filter_max_features < effective_filter_min_variables) {
      stop(
        "filter_max_features is smaller than the minimum design size required by learner '",
        learner_id, "' (", effective_filter_min_variables,
        " assay feature(s) after covariate adjustment).", call. = FALSE
      )
    }
  }
  if (isTRUE(permutation_calibration)) {
    min_perm_for_bh05 <- ceiling(ncol(mat) / 0.05) - 1L
    if (max_permutation_replicates < min_perm_for_bh05) {
      warning(
        "max_permutation_replicates=", max_permutation_replicates,
        " limits empirical P-value resolution; with ", ncol(mat),
        " tested features, BH q=0.05 may require substantially more permutations.",
        call. = FALSE
      )
    }
  }
  if (selection_method == "PERT" && !isTRUE(use_gpd)) {
    min_perm_for_bh05 <- ceiling(ncol(mat) / 0.05) - 1L
    if (max_permutation_replicates < min_perm_for_bh05) {
      warning(
        "max_permutation_replicates=", max_permutation_replicates,
        " limits empirical P-value resolution for PERT; consider use_gpd=TRUE ",
        "or more permutations when tail resolution is required.", call. = FALSE
      )
    }
  }
  workload_estimate <- NULL
  if (isTRUE(empirical_inference_active)) {
    estimated_bootstrap_fits <- as.double(bootstrap_replicates) *
      (as.double(max_permutation_replicates) + 1)
    workload_estimate <- list(
      estimated_bootstrap_fits = estimated_bootstrap_fits,
      permutation_replicates = as.integer(permutation_replicates),
      max_permutation_replicates = as.integer(max_permutation_replicates),
      runtime_check = runtime_check
    )
    if (estimated_bootstrap_fits >= 10000 && runtime_check != "none") {
      warning(
        "Permutation inference requires ",
        format(as.double(bootstrap_replicates) * (1 + permutation_replicates),
               big.mark = ",", scientific = FALSE),
        " bootstrap fit attempts if the initial permutations suffice; the upper limit is ",
        format(estimated_bootstrap_fits, big.mark = ",", scientific = FALSE), ".",
        call. = FALSE
      )
    }
  }
  inform(paste(date(), "", sep=" -- INIT process completed, start analyzing "), '\n')

  ## Process user/network/omics priors and convert to penalty_factor
  penalty_factor <- NULL
  final_prior_weights <- NULL
  omics_prior_weights <- NULL
  network_prior_weights <- NULL
  network_prior_details <- NULL

  if (network_prior %in% c("auto", "custom", "manual")) {
    inform("Preparing network priors...")
    network_prior_details <- build_omics_network_prior(
      feature_names = colnames(mat),
      omics_groups = omics_groups,
      omics_type = omics_type,
      network_snapshots = network_snapshots,
      network_mode = network_prior,
      network_sources = network_sources,
      network_source_weights = network_source_weights,
      feature_mapping = feature_mapping,
      annotation_bundle = annotation_bundle,
      custom_sources = custom_sources,
      hetionet_disease_id = hetionet_disease_id,
      network_options = network_options,
      network_min_coverage = network_min_coverage,
      strength = network_strength,
      lower = final_prior_lower,
      upper = final_prior_upper,
      source_error_action = network_source_error_action,
      return_report = TRUE
    )
    network_prior_weights <- network_prior_details$weights[colnames(mat)]
    if (any(!is.finite(network_prior_weights)) || any(network_prior_weights <= 0)) {
      stop("Network prior returned invalid feature weights.", call. = FALSE)
    }
    final_prior_weights <- network_prior_weights
    inform(paste(date(), "", sep=paste0(" -- Using ", network_prior, " network prior ")), '\n')
    retained_sources <- network_prior_details$source_summary
    retained_sources <- retained_sources[retained_sources$status == "retained", , drop = FALSE]
    if (nrow(retained_sources)) {
      source_text <- paste(
        paste0(retained_sources$block, ":", retained_sources$source, "=",
               signif(retained_sources$effective_weight, 3)),
        collapse = ", "
      )
      inform(paste0("  Retained network sources: ", source_text), '\n')
    }
  }

  if (!is.null(prior_features)) {
    user_prior <- .omicsbag_user_feature_prior(
      feature_names = colnames(mat),
      prior_features = prior_features,
      prior_feature_weight = prior_feature_weight,
      lower = final_prior_lower,
      upper = final_prior_upper
    )
    final_prior_weights <- user_prior$weights
    inform(paste(date(), "", sep = " -- Using user-defined prior feature set "), '\n')
    inform(sprintf(
      "  Matched %d model features from %d prior identifiers; boost = %.3f",
      length(user_prior$matched_features), length(prior_features),
      prior_feature_weight
    ), '\n')
  }

  if (!is.null(prior_weights)) {
    if (!is.numeric(prior_weights)) {
      stop("prior_weights must be a numeric vector")
    }
    if (any(!is.finite(prior_weights))) {
      stop("prior_weights must contain only finite values")
    }
    if (any(prior_weights <= 0)) {
      stop("prior_weights must contain only strictly positive values; zero would imply an infinite penalty factor")
    }

    prior_names <- names(prior_weights)
    if (!is.null(prior_names)) {
      if (any(is.na(prior_names)) || any(prior_names == "")) {
        stop("All named prior_weights entries must have non-empty feature names")
      }
      if (anyDuplicated(prior_names)) {
        stop("prior_weights names must be unique")
      }

      extra_prior <- setdiff(prior_names, colnames(mat))
      if (length(extra_prior) > 0) {
        stop("prior_weights contains features not present in data: ", paste(extra_prior, collapse = ", "))
      }
      aligned_prior_weights <- stats::setNames(rep(1, ncol(mat)), colnames(mat))
      aligned_prior_weights[prior_names] <- prior_weights
      prior_weights <- aligned_prior_weights
    } else if (length(prior_weights) != ncol(mat)) {
      stop("Length of prior_weights must equal the number of features")
    }

    names(prior_weights) <- colnames(mat)
    if (any(prior_weights < final_prior_lower | prior_weights > final_prior_upper)) {
      stop(sprintf(
        "prior_weights must lie within final_prior_bounds [%.4g, %.4g]; " ,
        final_prior_lower, final_prior_upper), call. = FALSE
      )
    }
    final_prior_weights <- prior_weights

    inform(paste(date(), "", sep=" -- Using biological prior weights "), '\n')
    inform(sprintf("  Prior weights range: [%.3f, %.3f]",
                    min(prior_weights), max(prior_weights)), '\n')
  }

  size_prior_details <- NULL
  if (size_prior == "stabilized") {
    if (is.null(omics_groups)) {
      stop("size_prior='stabilized' requires omics_groups.", call. = FALSE)
    }
    size_prior_details <- .omicsbag_size_prior_feature_weights(
      feature_names = colnames(mat),
      omics_groups = omics_groups,
      size_gamma = size_gamma
    )
    omics_prior_weights <- size_prior_details$feature_weights

    if (is.null(final_prior_weights)) {
      final_prior_weights <- omics_prior_weights
    } else {
      final_prior_weights <- combine_prior_weights(
        final_prior_weights, omics_prior_weights,
        normalize = FALSE, rebound = TRUE, final_lower = final_prior_lower,
        final_upper = final_prior_upper
      )
    }
    final_prior_weights <- pmin(
      pmax(final_prior_weights, final_prior_lower), final_prior_upper
    )
    omics_prior_weights <- pmin(
      pmax(omics_prior_weights, final_prior_lower), final_prior_upper
    )

    inform(paste(date(), "", sep=" -- Using stabilized omics-size prior "), '\n')
    inform(sprintf(
      "  Block weights (gamma=%.3f): %s",
      size_gamma,
      paste(
        names(size_prior_details$block_weights),
        signif(size_prior_details$block_weights, 4),
        sep = "=", collapse = ", "
      )
    ), '\n')
  }

  custom_omics_details <- NULL
  if (size_prior == "custom") {
    if (is.null(omics_groups)) {
      stop("size_prior='custom' requires omics_groups.", call. = FALSE)
    }
    custom_omics_details <- .omicsbag_custom_omics_feature_weights(
      feature_names = colnames(mat),
      omics_groups = omics_groups,
      omics_weights = omics_weights
    )
    custom_omics_prior_weights <- custom_omics_details$feature_weights

    if (is.null(final_prior_weights)) {
      final_prior_weights <- custom_omics_prior_weights
    } else {
      final_prior_weights <- combine_prior_weights(
        final_prior_weights, custom_omics_prior_weights,
        normalize = FALSE, rebound = TRUE, final_lower = final_prior_lower,
        final_upper = final_prior_upper
      )
    }
    final_prior_weights <- pmin(
      pmax(final_prior_weights, final_prior_lower), final_prior_upper
    )
    custom_omics_prior_weights <- pmin(
      pmax(custom_omics_prior_weights, final_prior_lower), final_prior_upper
    )

    inform(paste(date(), "", sep=" -- Using custom omics-block prior "), '\n')
    inform(sprintf(
      "  Custom block weights (normalized): %s",
      paste(
        names(custom_omics_details$block_weights),
        signif(custom_omics_details$block_weights, 4),
        sep = "=", collapse = ", "
      )
    ), '\n')
  }

  if (!is.null(final_prior_weights)) {
    names(final_prior_weights) <- colnames(mat)
    full_prior_application <- omicsbag_learner_apply_feature_prior(
      learner = learner,
      prior_weights = final_prior_weights,
      strength = 1,
      feature_names = colnames(mat),
      control = learner_control
    )
    # A learner may implement biological priors through penalty factors,
    # learner-native control (for example feature/split sampling or feature
    # scaling), or both.  Propagate the validated adapter control so non-penalty
    # prior mechanisms are not silently dropped by the bootstrap/OOB workflow.
    learner_control <- full_prior_application$control
    penalty_factor <- full_prior_application$penalty_factor
    if (!is.null(penalty_factor)) names(penalty_factor) <- colnames(mat)

    inform(sprintf("  Final feature prior range: [%.3f, %.3f]",
                    min(final_prior_weights), max(final_prior_weights)), '\n')
    inform(paste0("  Learner prior mechanism: ",
                  learner_capabilities$feature_prior_type), '\n')
    if (!is.null(penalty_factor)) {
      inform(sprintf("  Penalty factors range: [%.3f, %.3f]",
                      min(penalty_factor), max(penalty_factor)), '\n')
    }
  }

  tested_features <- colnames(mat)

  if (selection_method == "PST" &&
      (!is.null(final_prior_weights) &&
       length(unique(round(final_prior_weights, 12))) > 1L)) {
    warning(
      "PST assumes approximately exchangeable null selection probabilities. ",
      "Non-uniform prior/omics feature preferences violate this assumption; PST is ",
      "exploratory here. Prefer CEP or outcome permutation for primary inference.",
      call. = FALSE
    )
  }

  # A training-wide fold assignment is needed only for optional global alpha
  # tuning. Every bootstrap model fit below constructs its own unique-inbag CV
  # folds, identically for frequency and OOB weighting.
  cv_foldid_original <- if (isTRUE(learner_capabilities$internal_cv) &&
                            !is.null(alpha_grid)) {
    if (!is.null(foldid)) foldid else .make_omicsbag_foldid(
      out.mat, family, nfolds,
      seed = .omicsbag_derive_seed(seed, 700001L),
      groups = cv_group
    )
  } else {
    NULL
  }
  alpha_foldid <- cv_foldid_original
  if (!is.null(alpha_grid)) {
    inform("Tuning learner alpha...")
    alpha_design <- .append_omicsbag_covariates(
      mat, penalty_factor, covariates
    )
    alpha_tuning_result <- .tune_omicsbag_alpha(
      x = alpha_design$x,
      y = out.mat,
      family = family,
      alpha_grid = alpha_grid,
      alpha_selection = alpha_selection,
      nfolds = nfolds,
      penalty_factor = alpha_design$penalty_factor,
      seed = if (is.null(seed)) NULL else as.integer(seed),
      stability_boot_n = as.integer(alpha_stability_replicates),
      stability_top_k = as.integer(alpha_stability_top_k),
      stability_min_valid_rate = alpha_stability_min_valid_rate,
      lambda_type = lambda_type,
      groups = cv_group,
      foldid = alpha_foldid,
      cox_ties = glmnet_cox_ties
    )
    alpha <- alpha_tuning_result$alpha
    alpha_tuning <- alpha_tuning_result$tuning
    inform(
      sprintf(
        "Selected alpha %.3f using %s across candidates: %s",
        alpha,
        alpha_selection,
        paste(sort(unique(alpha_grid)), collapse = ", ")
      ),
      "\n"
    )
  }

  boot.once<-function(sampleIndex,
                      use_aggregation=c("frequency", "oob"), outcome_data=out.mat,
                      calculate_oob=TRUE, alpha_value=alpha,
                      bootstrap_id=NA_integer_){

    oob_indices <- setdiff(seq_len(nrow(mat)), sampleIndex)

    assay_x <- mat[sampleIndex, , drop = FALSE]
    effectdata.y <- outcome_data[sampleIndex, , drop = FALSE]
    if (!is.null(covariates)) {
      covariates.boot <- covariates[sampleIndex, , drop = FALSE]
    } else {
      covariates.boot <- NULL
    }

    filtered_features <- NULL
    if (filter_method != "none") {
      filtered_index <- .omicsbag_filter(
        fmat = assay_x,
        fout.mat = effectdata.y,
        covariates = covariates.boot,
        filter_method = filter_method,
        family = family,
        filter_threshold_method = filter_threshold_method,
        filter_fdr_cutoff = filter_fdr_cutoff,
        filter_rank_fraction = filter_rank_fraction,
        filter_min_features = effective_filter_min_variables,
        filter_max_features = filter_max_features,
        cox_ties = if (is.null(filter_cox_ties)) "efron" else filter_cox_ties
      )
      if (length(filtered_index) &&
          (any(!is.finite(filtered_index)) ||
           any(filtered_index != as.integer(filtered_index)) ||
           any(filtered_index < 1L | filtered_index > ncol(assay_x)) ||
           anyDuplicated(filtered_index))) {
        stop("Internal filter returned invalid or duplicated feature indices.",
             call. = FALSE)
      }
      filtered_features <- colnames(assay_x)[as.integer(filtered_index)]
      if (!length(filtered_features)) {
        return(list(
          selected = character(0), model = NULL,
          weight = if (use_aggregation == "oob") 0 else 1,
          oob_score = if (use_aggregation == "oob") 0 else NA_real_,
          oob_valid = if (use_aggregation == "oob") FALSE else NA,
          oob_failure_reason = if (use_aggregation == "oob")
            "filter_selected_no_features" else "not_applicable",
          fit_failure_reason = "filter_selected_no_features",
          cv_foldid = integer(0), valid_fit = FALSE
        ))
      }
    }
    biological_feature_names <- if (is.null(filtered_features)) {
      colnames(assay_x)
    } else {
      filtered_features
    }
    assay_x <- assay_x[, biological_feature_names, drop = FALSE]
    penalty_subset <- if (is.null(penalty_factor)) NULL else
      penalty_factor[biological_feature_names]
    design <- .append_omicsbag_covariates(
      assay_x, penalty_subset, covariates.boot
    )
    effectdata.x <- design$x
    current_penalty_factor <- design$penalty_factor

    if (isTRUE(learner_capabilities$internal_cv)) {
      # Every voting strategy uses the same leakage-safe bootstrap fitting path.
      # Internal CV folds are built from unique in-bag samples only and then
      # mapped back to duplicated bootstrap rows. This prevents the OOB-vs-
      # frequency comparison from being confounded by different CV folds.
      unique_inbag <- unique(sampleIndex)
      if (length(unique_inbag) < 3L) {
        return(list(
          selected = character(0), model = NULL,
          weight = if (use_aggregation == "oob") 0 else 1,
          oob_score = if (use_aggregation == "oob") 0 else NA_real_,
          oob_valid = if (use_aggregation == "oob") FALSE else NA,
          oob_failure_reason = if (use_aggregation == "oob")
            "insufficient_unique_inbag_for_cv" else "not_applicable",
          fit_failure_reason = "insufficient_unique_inbag_for_cv",
          cv_foldid = integer(0),
          valid_fit = FALSE
        ))
      }
      fold_unique <- tryCatch({
        if (!is.null(foldid)) {
          .validate_omicsbag_foldid(
            foldid[unique_inbag], n = length(unique_inbag), nfolds = nfolds,
            name = "foldid after bootstrap subsetting"
          )
        } else {
          .make_omicsbag_foldid(
            outcome_data[unique_inbag, , drop = FALSE], family, nfolds,
            seed = .omicsbag_derive_seed(seed, 710001L, as.integer(bootstrap_id)),
            groups = if (is.null(cv_group)) NULL else cv_group[unique_inbag]
          )
        }
      }, error = function(e) e)
      if (inherits(fold_unique, "error")) {
        return(list(
          selected = character(0), model = NULL,
          weight = if (use_aggregation == "oob") 0 else 1,
          oob_score = if (use_aggregation == "oob") 0 else NA_real_,
          oob_valid = if (use_aggregation == "oob") FALSE else NA,
          oob_failure_reason = if (use_aggregation == "oob")
            "insufficient_unique_inbag_for_cv" else "not_applicable",
          fit_failure_reason = "insufficient_unique_inbag_for_cv",
          cv_foldid = integer(0),
          valid_fit = FALSE
        ))
      }
      fold_map <- stats::setNames(as.integer(fold_unique), as.character(unique_inbag))
      foldid_boot <- match(
        unname(fold_map[as.character(sampleIndex)]),
        sort(unique(fold_map))
      )
    } else {
      foldid_boot <- NULL
    }

    boot.indiv <- function() {
      out <- effectdata.y
      foldid_use <- foldid_boot
      fit_penalty_factor <- current_penalty_factor

      if (isTRUE(learner_capabilities$internal_cv) &&
          length(unique(foldid_use)) < 3L) {
        return(list(
          selected = character(0), model = NULL,
          failure_reason = "fewer_than_three_cv_folds"
        ))
      }
      fit_control <- learner_control
      learner_fit_seed <- .omicsbag_derive_seed(
        seed, 720001L,
        if (is.finite(bootstrap_id)) as.integer(bootstrap_id) else 0L
      )
      if (isTRUE(is_glmnet_learner)) {
        fit_control$alpha <- alpha_value
        fit_control$lambda_type <- lambda_type
        fit_control$cox_ties <- glmnet_cox_ties
      }
      fit_attempt <- tryCatch({
        native_model <- .omicsbag_learner_fit(
          learner = learner,
          x = effectdata.x,
          y = out,
          family = family,
          foldid = foldid_use,
          nfolds = nfolds,
          penalty_factor = fit_penalty_factor,
          control = fit_control,
          seed = learner_fit_seed
        )
        selected <- .omicsbag_learner_selected_features(
          learner = learner,
          model = native_model,
          feature_names = biological_feature_names,
          family = family,
          control = fit_control
        )
        list(model = native_model, selected = selected)
      }, error = function(e) {
        structure(
          list(message = conditionMessage(e), classes = class(e)),
          class = "omicsbag_fit_error"
        )
      })

      if (inherits(fit_attempt, "omicsbag_fit_error")) {
        return(list(
          selected = character(0), model = NULL,
          fit_seed = learner_fit_seed,
          failure_reason = "learner_fit_or_extract_failed",
          failure_message = fit_attempt$message,
          failure_class = fit_attempt$classes[[1L]],

          cv_foldid = foldid_use
        ))
      }
      sel <- fit_attempt$selected
      return(list(
        selected = sel,
        model = fit_attempt$model,
        fit_seed = learner_fit_seed,
        model_size = length(sel),

        cv_foldid = foldid_use,
        failure_reason = NA_character_
      ))
    }

    # A bootstrap call fits one model.  Parallelism is controlled by the
    # outer bagging loop; keeping this inner step serial avoids nested workers.
    selection <- boot.indiv()

    # Calculate OOB weight if using performance-based weighting.  A zero score
    # can be a valid below-random/low-skill model, so validity is tracked
    # separately from the numeric score.
    oob_weight <- if (use_aggregation == "oob") 0 else 1
    oob_valid <- NA
    oob_failure_reason <- if (use_aggregation == "oob") "not_scored" else "not_applicable"

    if (use_aggregation == "oob" && calculate_oob &&
        length(oob_indices) > 0) {
      oob_valid <- FALSE
      if (is.null(selection$model)) {
        oob_failure_reason <- "model_fit_failed"
      } else {
        model <- selection$model

        X_oob <- mat[oob_indices, biological_feature_names, drop = FALSE]
        if (!is.null(covariates)) {
          X_oob <- cbind(X_oob, covariates[oob_indices, , drop = FALSE])
        }

        y_oob <- outcome_data[oob_indices, , drop=FALSE]

        prediction_type <- if (family == "cox") "link" else "response"
        prediction_control <- learner_control
        if (isTRUE(is_glmnet_learner)) {
          prediction_control$alpha <- alpha_value
          prediction_control$lambda_type <- lambda_type
          prediction_control$cox_ties <- glmnet_cox_ties
        }
        prediction_probe <- tryCatch(
          .omicsbag_learner_predict(
            learner = learner, model = model, newx = X_oob,
            family = family, prediction_type = prediction_type,
            control = prediction_control
          ),
          error = function(e) structure(
            list(message = conditionMessage(e)),
            class = "omicsbag_prediction_error"
          )
        )
        if (inherits(prediction_probe, "omicsbag_prediction_error")) {
          oob_failure_reason <- "oob_prediction_failed"
        } else {
          oob_weight <- .omicsbag_oob_weight(
            y_oob = y_oob, family = family,
            y_inbag = effectdata.y, pred = prediction_probe,
            oob_score_metric = oob_score_metric,
            oob_multiclass_metric = oob_multiclass_metric,
            oob_min_class = as.integer(oob_min_class),
            oob_min_event = as.integer(oob_min_event)
          )
          oob_valid <- isTRUE(attr(oob_weight, "oob_valid"))
          helper_reason <- attr(oob_weight, "oob_failure_reason")
          oob_failure_reason <- if (is.null(helper_reason)) {
            if (oob_valid) "valid_score" else "invalid_oob_score"
          } else {
            as.character(helper_reason)[1L]
          }
          oob_weight <- as.numeric(oob_weight)[1L]
        }

      }
    } else if (use_aggregation == "oob" && calculate_oob &&
               length(oob_indices) == 0) {
      oob_valid <- FALSE
      oob_failure_reason <- "no_oob_samples"
    }

    # Capture fit metadata independently of the native learner model.
    first_model_cv_foldid <- if (!is.null(selection$cv_foldid))
      selection$cv_foldid else foldid_boot

    # Retain a fitted bootstrap model only when explicitly requested.
    if (!isTRUE(keep_bootstrap_models)) selection$model <- NULL

    return(list(
      selected=selection$selected,
      model=selection$model,
      fit_seed=if (!is.null(selection$fit_seed)) selection$fit_seed else NA_integer_,
      weight=oob_weight,
      oob_score=if (use_aggregation == "oob") oob_weight else NA_real_,
      oob_valid=oob_valid,
      oob_failure_reason=oob_failure_reason,
      oob_n=length(oob_indices),
      n_unique_inbag=length(unique(sampleIndex)),
      n_duplicate_inbag=length(sampleIndex) - length(unique(sampleIndex)),
      model_size=if (!is.null(selection$model_size)) selection$model_size else 0L,
      fit_failure_reason=if (!is.null(selection$failure_reason)) selection$failure_reason else NA_character_,
      fit_failure_message=if (!is.null(selection$failure_message)) selection$failure_message else NA_character_,
      fit_failure_class=if (!is.null(selection$failure_class)) selection$failure_class else NA_character_,
      cv_foldid=first_model_cv_foldid,
      valid_fit = is.na(if (is.null(selection$failure_reason)) NA_character_ else
          as.character(selection$failure_reason)[1L])
    ))
  }

  bagging<-function(outcome_data=out.mat,
                    index.list.bootonce=bootstrap_index_list, calculate_oob=TRUE,
                    alpha_value=alpha, show_progress=FALSE){
    marker_candidate <- colnames(mat)
    if (is.null(index.list.bootonce)) {
      index.list.bootonce<-list()
      for(i in 1:bootstrap_replicates){
        sampleindex2 <- sample.int(nrow(mat), sample_count, replace = bootstrap_replace)
        index.list.bootonce[[i]]<-sampleindex2
      }
    }

    ids <- seq_along(index.list.bootonce)
    workers <- if (use_parallel) min(cores, length(ids)) else 1L
    if (show_progress) progress("Bootstrap", 0L, length(ids))
    fit_bag <- function(i) {
      result <- boot.once(index.list.bootonce[[i]], use_aggregation = aggregation,
                          outcome_data = outcome_data, calculate_oob = calculate_oob,
                          alpha_value = alpha_value, bootstrap_id = i)
      if (show_progress) {
        # Prescheduled fork workers receive indices in round-robin order.
        worker <- (i - 1L) %% workers + 1L
        done <- (i - 1L) %/% workers + 1L
        total <- (length(ids) - worker) %/% workers + 1L
        if (done %% ceiling(total / 10) == 0L || done == total) {
          label <- if (workers == 1L) "Bootstrap" else paste("Bootstrap worker", worker)
          progress(label, done, total)
        }
      }
      result
    }
    if (use_parallel) {
      selecVlist1 <- parallel::mclapply(ids, fit_bag, mc.cores = cores,
                                        mc.preschedule = TRUE, mc.cleanup = TRUE)
      if (show_progress) progress("Bootstrap", length(ids), length(ids))
    } else {
      selecVlist1 <- lapply(ids, fit_bag)
    }

    {
      # Each call returns one observed-score vector. Outcome permutations call
      # this function repeatedly with a permuted outcome and reuse the same
      # bootstrap index list; no separate nested permutation branch is needed.
      if (aggregation == "frequency") {
        out.vec<-rep(0,length(marker_candidate))
        names(out.vec)<-marker_candidate
        all_selections <- lapply(selecVlist1, function(x) x$selected)
        tablecount1 <- table(unlist(all_selections))
        out.vec[intersect(names(tablecount1), names(out.vec))] <- tablecount1[intersect(names(tablecount1), names(out.vec))]
        return(list(
          scores=out.vec, frequency_scores=out.vec,
          weighted_scores=NULL, weights=NULL,
          bootstrap_diagnostics=selecVlist1,
          index_list=index.list.bootonce,
          fit_valid=vapply(selecVlist1, function(x) isTRUE(x$valid_fit), logical(1))
        ))  # Return list for consistency
      } else {
        weighted_scores <- rep(0, length(marker_candidate))
        names(weighted_scores) <- marker_candidate
        all_weights <- numeric(bootstrap_replicates)

        for (i in 1:bootstrap_replicates) {
          current_weight <- selecVlist1[[i]]$weight
          if (length(current_weight) != 1 || !is.finite(current_weight) ||
              current_weight < 0) {
            current_weight <- 0
          }
          all_weights[i] <- current_weight
        }

        fit_valid <- vapply(
          selecVlist1, function(item) isTRUE(item$valid_fit), logical(1)
        )
        valid_weights <- fit_valid & vapply(
          selecVlist1, function(item) isTRUE(item$oob_valid), logical(1)
        )

        all_weights <- .omicsbag_transform_oob_weights(
          all_weights,
          strategy = oob_weight_strategy,
          gamma = oob_gamma,
          valid = valid_weights,
          bounds = oob_weight_bounds
        )
        weighted_scores[] <- 0
        for (i in 1:bootstrap_replicates) {
          selected_vars <- selecVlist1[[i]]$selected
          valid_vars <- intersect(selected_vars, marker_candidate)
          if (length(valid_vars)) {
            weighted_scores[valid_vars] <- weighted_scores[valid_vars] +
              all_weights[i]
          }
        }

        # Normalize by the retained OOB weights. If no positive OOB weight
        # remains, the OOB denominator is undefined; retain the already
        # computed ordinary frequency scores as an explicit fallback.
        sum_weights <- sum(all_weights)
        if (!is.finite(sum_weights) || sum_weights <= 0) {
          frequency_scores <- rep(0, length(marker_candidate))
          names(frequency_scores) <- marker_candidate
          frequency_table <- table(unlist(lapply(
            selecVlist1, function(x) x$selected
          )))
          frequency_matches <- intersect(names(frequency_table), marker_candidate)
          frequency_scores[frequency_matches] <- frequency_table[frequency_matches]
          warning(
            "No positive OOB weight remained after reliability checks; ",
            "returning ordinary Frequency aggregation instead.",
            call. = FALSE
          )
          return(list(
            scores = frequency_scores,
            frequency_scores = frequency_scores,
            weighted_scores = NULL,
            weights = all_weights,
            bootstrap_diagnostics = selecVlist1,
            index_list = index.list.bootonce,
            fit_valid = fit_valid,
            oob_fallback_used = TRUE,
            oob_fallback_reason = "no_positive_oob_weight"
          ))
        }
        final_scores <- weighted_scores / sum_weights * max(1L, sum(fit_valid))

        frequency_scores <- rep(0, length(marker_candidate))
        names(frequency_scores) <- marker_candidate
        frequency_table <- table(unlist(lapply(
          selecVlist1, function(x) x$selected
        )))
        frequency_matches <- intersect(names(frequency_table), marker_candidate)
        frequency_scores[frequency_matches] <- frequency_table[frequency_matches]
        return(list(
          scores=final_scores,
          frequency_scores=frequency_scores,
          weighted_scores=final_scores,
          weights=all_weights,
          bootstrap_diagnostics=selecVlist1,
          index_list=index.list.bootonce,
          fit_valid=fit_valid
        ))
      }
    }
  }

  summarize_bootstrap <- function(diagnostics) {
    if (is.null(diagnostics) || !length(diagnostics)) return(data.frame())
    data.frame(
      bootstrap_id = seq_along(diagnostics),
      valid_fit = vapply(diagnostics, function(x) {
        if (!is.null(x$valid_fit)) return(isTRUE(x$valid_fit))
        reason <- if (is.null(x$fit_failure_reason)) NA_character_ else
          as.character(x$fit_failure_reason)[1L]
        is.na(reason) || !nzchar(reason)
      }, logical(1)),
      fit_seed = vapply(diagnostics, function(x)
        if (is.null(x$fit_seed)) NA_integer_ else as.integer(x$fit_seed)[1], integer(1)),
      model_size = vapply(diagnostics, function(x)
        if (is.null(x$model_size)) 0L else as.integer(x$model_size)[1], integer(1)),
      fit_failure_reason = vapply(diagnostics, function(x)
        if (is.null(x$fit_failure_reason)) NA_character_ else as.character(x$fit_failure_reason)[1], character(1)),
      oob_raw_score = vapply(diagnostics, function(x)
        if (is.null(x$oob_score)) NA_real_ else as.numeric(x$oob_score)[1], numeric(1)),
      oob_valid = vapply(diagnostics, function(x)
        if (is.null(x$oob_valid)) NA else isTRUE(x$oob_valid), logical(1)),
      oob_failure_reason = vapply(diagnostics, function(x)
        if (is.null(x$oob_failure_reason)) NA_character_ else as.character(x$oob_failure_reason)[1], character(1)),
      oob_n = vapply(diagnostics, function(x)
        if (is.null(x$oob_n)) 0L else as.integer(x$oob_n)[1], integer(1)),
      n_unique_inbag = vapply(diagnostics, function(x)
        if (is.null(x$n_unique_inbag)) NA_integer_ else as.integer(x$n_unique_inbag)[1], integer(1)),
      n_duplicate_inbag = vapply(diagnostics, function(x)
        if (is.null(x$n_duplicate_inbag)) NA_integer_ else as.integer(x$n_duplicate_inbag)[1], integer(1)),
      fit_failure_message = vapply(diagnostics, function(x)
        if (is.null(x$fit_failure_message)) NA_character_ else as.character(x$fit_failure_message)[1], character(1)),
      fit_failure_class = vapply(diagnostics, function(x)
        if (is.null(x$fit_failure_class)) NA_character_ else as.character(x$fit_failure_class)[1], character(1))
    )
  }

  prepare_public_bootstrap_diagnostics <- function(diagnostics) {
    if (is.null(diagnostics)) return(NULL)
    lapply(diagnostics, function(item) {
      item$model <- NULL
      item
    })
  }

  # Fit the observed bagging ensemble and construct the feature-score table.
  weight_distribution <- NULL
  bootstrap_diagnostics <- NULL
  bootstrap_index_list <- bootstrap_indices
  if (!is.null(bootstrap_index_list)) {
    if (!is.list(bootstrap_index_list) ||
        length(bootstrap_index_list) != bootstrap_replicates ||
        any(!vapply(bootstrap_index_list, is.numeric, logical(1)))) {
      stop("bootstrap_indices must be a list of numeric index vectors with length bootstrap_replicates.", call. = FALSE)
    }
    bootstrap_index_list <- lapply(bootstrap_index_list, as.integer)
    if (any(vapply(bootstrap_index_list, function(z) {
      length(z) != sample_count || any(!is.finite(z)) || any(z < 1L | z > nrow(mat))
    }, logical(1)))) {
      stop("bootstrap_indices contain invalid sample indices or incorrect bag sizes.", call. = FALSE)
    }
  }
  frequency_scores <- NULL
  weighted_scores <- NULL
  weighted_pvalue <- NULL
  weighted_fdr <- NULL
  weighted_pst <- NULL
  permutation_scores_internal <- NULL
  permutation_diagnostics <- NULL
  pert_scores_internal <- NULL
  p_value_source <- "none"

  inform(paste(date(), "", sep=" -- start calculating observed frequency "), '\n')
  bagging_result <- bagging(show_progress = verbose)
  aggregation_fallback_used <- isTRUE(bagging_result$oob_fallback_used)
  aggregation_fallback_reason <- if (aggregation_fallback_used) {
    as.character(bagging_result$oob_fallback_reason)[1L]
  } else {
    NULL
  }
  if (aggregation_fallback_used) aggregation <- "frequency"
  frequency_scores <- bagging_result$frequency_scores
  weighted_scores <- bagging_result$weighted_scores
  weight_distribution <- bagging_result$weights
  bootstrap_diagnostics <- bagging_result$bootstrap_diagnostics
  bootstrap_index_list <- bagging_result$index_list
  observed_score <- bagging_result$scores
  nonzero <- which(observed_score > 0)
  observed_score <- observed_score[nonzero]
  res.df <- data.frame(
    feature = names(observed_score),
    frequency = as.integer(frequency_scores[names(observed_score)]),
    score = as.numeric(observed_score),
    score_type = rep(
      if (aggregation == "oob") "oob_weighted" else "frequency",
      length(observed_score)
    ),
    stringsAsFactors = FALSE
  )
  res.df$.feature_index <- match(res.df$feature, colnames(mat))

  bootstrap_summary <- summarize_bootstrap(bootstrap_diagnostics)
  if (nrow(bootstrap_summary) && "fit_failure_message" %in% names(bootstrap_summary)) {
    failure_messages <- bootstrap_summary$fit_failure_message
    failure_messages <- failure_messages[!is.na(failure_messages) &
                                         nzchar(failure_messages)]
    if (length(failure_messages)) {
      common_failures <- sort(table(failure_messages), decreasing = TRUE)
      warning(
        "Bootstrap model-fit failures (most common): ",
        paste(utils::head(names(common_failures), 3L),
              " (n=", as.integer(utils::head(common_failures, 3L)), ")",
              collapse = "; "), call. = FALSE
      )
    }
  }
  bootstrap_cv_fold_counts <- if (isTRUE(learner_capabilities$internal_cv) &&
                                   length(bootstrap_diagnostics)) {
    vapply(bootstrap_diagnostics, function(item) {
      fold <- item$cv_foldid
      if (is.null(fold) || !length(fold)) return(NA_integer_)
      as.integer(length(unique(fold)))
    }, integer(1L))
  } else {
    integer()
  }
  bootstrap_cv_fold_counts_valid <- bootstrap_cv_fold_counts[
    is.finite(bootstrap_cv_fold_counts) & bootstrap_cv_fold_counts > 0L
  ]
  fit_valid_count <- if (nrow(bootstrap_summary)) {
    sum(bootstrap_summary$valid_fit, na.rm = TRUE)
  } else 0L
  fit_valid_rate <- if (bootstrap_replicates > 0) fit_valid_count / bootstrap_replicates else NA_real_
  if (fit_valid_count < 1L) {
    stop("No valid bootstrap model fits were available for scoring.", call. = FALSE)
  }
  if (is.finite(fit_valid_rate) &&
      fit_valid_rate < min_bootstrap_fit_rate) {
    stop(sprintf(
      "Only %d/%d bootstrap fits were valid (%.1f%%; required %.1f%%).",
      fit_valid_count, bootstrap_replicates, 100 * fit_valid_rate,
      100 * min_bootstrap_fit_rate
    ), call. = FALSE)
  }
  # Keep the bounded OOB weighted selection rate separate from the count-scale
  # score used for ranking/CEP. The score is rate * valid-fit count;
  # exposing the rate directly prevents downstream analyses from treating the
  # scaled score as a probability while preserving all existing ranking logic.
  if (aggregation == "oob") {
    res.df$weighted_selection_rate <- as.numeric(res.df$score) / fit_valid_count
  }
  public_bootstrap_diagnostics <- if (isTRUE(keep_bootstrap_diagnostics)) {
    prepare_public_bootstrap_diagnostics(bootstrap_diagnostics)
  } else {
    NULL
  }
  public_bootstrap_models <- if (isTRUE(keep_bootstrap_models) &&
                                 length(bootstrap_diagnostics)) {
    lapply(bootstrap_diagnostics, function(item) item$model)
  } else {
    NULL
  }
  use_oob_label <- aggregation == "oob"
  cep_status <- if (selection_method == "CEP") "pending" else "not_applicable"
  cep_elbow_positions <- integer()
  cep_chosen_position <- NA_integer_
  cep_score_cutoff <- NA_real_
  cep_sensitivity_used <- NA_real_
  cep_failure_reason <- if (selection_method == "CEP") "pending" else "not_applicable"
  cep_selected_features <- if (selection_method == "CEP") character() else NULL
  filter_method_resolved <- if (identical(filter_method, "auto")) {
    if (identical(family, "cox")) "cox" else "spearman"
  } else filter_method
  session <- omicsbag_session_info()
  settings <- list(
    package_version = tryCatch(
      as.character(utils::packageVersion("OmicsBag")),
      error = function(e) NA_character_
    ),
    seed = seed,
    cores_requested = as.integer(cores_requested),
    cores_effective = as.integer(cores),
    aggregation = aggregation,
    aggregation_requested = aggregation_requested,
    aggregation_fallback_used = aggregation_fallback_used,
    aggregation_fallback_reason = aggregation_fallback_reason,
    oob_weight_strategy = if (aggregation == "oob") oob_weight_strategy else NULL,
    filter_method_requested = filter_method,
    filter_method_resolved = filter_method_resolved,
    filter_threshold_method = if (filter_method != "none") filter_threshold_method else NULL,
    filter_fdr_cutoff = if (filter_method != "none" && filter_threshold_method == "fdr") filter_fdr_cutoff else NULL,
    filter_rank_fraction = if (filter_method != "none" && filter_threshold_method == "rank") filter_rank_fraction else NULL,
    filter_min_features_requested = if (filter_method != "none") filter_min_features else NULL,
    filter_min_features_effective = if (filter_method != "none") effective_filter_min_variables else NULL,
    filter_max_features = if (filter_method != "none") filter_max_features else NULL,
    family = family,
    learner_id = learner_id,
    learner_capabilities = learner_capabilities,
    learner_control = learner_control,
    # Explicit resolved glmnet operating point. This is intentionally separate
    # from learner_control because alpha may be replaced by alpha-grid tuning
    # before the bagging run begins.
    glmnet_alpha_final = if (isTRUE(is_glmnet_learner)) as.numeric(alpha) else NULL,
    glmnet_lambda_type = if (isTRUE(is_glmnet_learner)) lambda_type else NULL,
    glmnet_alpha_tuned = if (isTRUE(is_glmnet_learner)) !is.null(alpha_grid) else NULL,
    alpha_stability_top_k_requested = if (isTRUE(is_glmnet_learner) &&
                                             !is.null(alpha_stability_top_k)) {
      as.integer(alpha_stability_top_k)
    } else NULL,
    alpha_stability_top_k_effective = if (!is.null(alpha_tuning) &&
                                             "stability_top_k_effective" %in% names(alpha_tuning)) {
      unique(stats::na.omit(alpha_tuning$stability_top_k_effective))[1L]
    } else NULL,
    top_k_tie_policy = if (!is.null(alpha_tuning) &&
                              "stability_rank_tie_policy" %in% names(alpha_tuning)) {
      unique(stats::na.omit(alpha_tuning$stability_rank_tie_policy))[1L]
    } else NULL,
    learner_packages = learner$packages,
    learner_package_versions = if (length(learner$packages)) {
      stats::setNames(vapply(learner$packages, function(package) {
        tryCatch(as.character(utils::packageVersion(package)),
                 error = function(e) NA_character_)
      }, character(1)), learner$packages)
    } else character(),
    bootstrap_replicates = as.integer(bootstrap_replicates),
    valid_fit_count = as.integer(fit_valid_count),
    valid_fit_rate = fit_valid_rate,
    bootstrap_sample_ratio = bootstrap_sample_ratio,
    bootstrap_sample_count = sample_count,
    bootstrap_replace = bootstrap_replace,
    nfolds_requested = nfolds_requested,
    nfolds_effective = if (isTRUE(learner_capabilities$internal_cv))
      as.integer(nfolds) else NA_integer_,
    bootstrap_cv_policy = if (isTRUE(learner_capabilities$internal_cv))
      "unique_inbag_per_bootstrap" else "not_applicable",
    bootstrap_cv_folds_min = if (length(bootstrap_cv_fold_counts_valid))
      as.integer(min(bootstrap_cv_fold_counts_valid)) else NA_integer_,
    bootstrap_cv_folds_median = if (length(bootstrap_cv_fold_counts_valid))
      as.numeric(stats::median(bootstrap_cv_fold_counts_valid)) else NA_real_,
    bootstrap_cv_folds_max = if (length(bootstrap_cv_fold_counts_valid))
      as.integer(max(bootstrap_cv_fold_counts_valid)) else NA_integer_,
    selection_method = selection_method,
    selection_method_requested = selection_method_requested,
    selection_method_effective = selection_method,
    cutoff_fallback_used = cutoff_fallback_used,
    cutoff_fallback_method = cutoff_fallback_method,
    cutoff_fallback_reason = cutoff_fallback_reason,
    cep_elbow = if (selection_method_requested == "CEP") cep_elbow else NULL,
    kneedle_sensitivity = if (selection_method == "CEP") kneedle_sensitivity else NULL,
    kneedle_auto_relax = if (selection_method == "CEP") isTRUE(kneedle_auto_relax) else NULL,
    kneedle_relax_factor = if (selection_method == "CEP" && isTRUE(kneedle_auto_relax)) kneedle_relax_factor else NULL,
    kneedle_min_sensitivity = if (selection_method == "CEP" && isTRUE(kneedle_auto_relax)) kneedle_min_sensitivity else NULL,
    use_gpd = if (selection_method == "PERT") isTRUE(use_gpd) else NULL,
    gpd_method = if (selection_method == "PERT" && isTRUE(use_gpd)) gpd_method else NULL,
    oob_score_metric = if (aggregation == "oob") oob_score_metric else NULL,
    oob_multiclass_metric = if (aggregation == "oob") oob_multiclass_metric else NULL,
    oob_gamma = if (aggregation == "oob") oob_gamma else NULL,
    oob_weight_bounds = if (aggregation == "oob" && oob_weight_strategy == "shrink") oob_weight_bounds else NULL,
    cep_status = cep_status,
    oob_min_class = if (aggregation == "oob") as.integer(oob_min_class) else NULL,
    oob_min_event = if (aggregation == "oob") as.integer(oob_min_event) else NULL,
    permutation = isTRUE(permutation_calibration),
    permutation_replicates = if (isTRUE(empirical_inference_active)) as.integer(permutation_replicates) else NULL,
    max_permutation_replicates = if (isTRUE(empirical_inference_active)) as.integer(max_permutation_replicates) else NULL,
    permutation_batch_size = if (selection_method == "PERT") as.integer(permutation_batch_size) else NULL,
    keep_permutation_scores = isTRUE(keep_permutation_scores),
    keep_bootstrap_indices = isTRUE(keep_bootstrap_indices),
    bootstrap_indices_supplied = !is.null(bootstrap_indices),
    bootstrap_hash = .omicsbag_object_fingerprint(bootstrap_index_list),
    foldid_supplied = !is.null(foldid),
    foldid_hash = .omicsbag_object_fingerprint(foldid),
    foldid_policy = if (is.null(foldid)) "generated_per_bootstrap_unique_inbag" else
      "user_supplied_sample_labels_mapped_to_bootstrap_bags",
    R_version = as.character(getRversion()),
    package_versions = session$package_versions,
    source_hash = session$source_hash,
    keep_bootstrap_models = isTRUE(keep_bootstrap_models),
    keep_bootstrap_diagnostics = isTRUE(keep_bootstrap_diagnostics),
    include_zero_features = isTRUE(include_zero_features),
    final_prior_bounds = if (prior_active) c(final_prior_lower, final_prior_upper) else NULL,
    frequency_pst_inference_status = if (aggregation == "frequency" &&
                                         selection_method == "PST") {
      "exploratory_bh_adjusted_shared_pi_assumption_not_verified"
    } else {
      "not_applicable"
    },
    pst_definition = if (selection_method == "PST") {
      "active_features_shared_binomial_v1"
    } else {
      "not_applicable"
    },
    # PST uses a shared null selection probability across the candidate feature
    # universe. OmicsBag records this as an exploratory exchangeability/common-pi
    # assumption rather than claiming that the assumption was empirically verified.
    pst_exchangeability_status = if (selection_method == "PST") {
      if (!is.null(final_prior_weights) &&
          length(unique(round(final_prior_weights, 12))) > 1L) {
        "likely_violated_by_nonuniform_feature_preference"
      } else {
        "shared_null_selection_probability_assumed_not_verified"
      }
    } else {
      "not_applicable"
    },
    permutation_multiplicity_methods = if (isTRUE(permutation_calibration)) {
      c("BH", "single_step_maxT")
    } else NULL,
    permutation_multiplicity_scope = if (isTRUE(permutation_calibration)) {
      "full_candidate_feature_universe"
    } else NULL,
    p_value_source = "none",
    min_bootstrap_fit_rate = min_bootstrap_fit_rate,
    min_valid_permutation_rate = if (isTRUE(empirical_inference_active)) min_valid_permutation_rate else NULL,
    runtime_check = runtime_check,
    workload_estimate = workload_estimate,
    gpd_warning_mode = gpd_warning_mode,
    gpd_min_exceedances = if (selection_method == "PERT" && isTRUE(use_gpd))
      as.integer(gpd_min_exceedances) else NULL,
    gpd_bootstrap_replicates = if (selection_method == "PERT" && isTRUE(use_gpd))
      as.integer(gpd_bootstrap_replicates) else NULL,
    # Filled after the permutation/GPD stage.  Initialising here prevents
    # settings from depending on evaluation order.
    gpd_fallback_count = if (selection_method == "PERT" && isTRUE(use_gpd)) 0L else NULL,
    gpd_fallback_reasons = if (selection_method == "PERT" && isTRUE(use_gpd)) integer() else NULL,
    positive_class_requested = if (is.null(positive_class)) NULL else
      as.character(positive_class),
    cox_event_requested = if (family == "cox") as.character(cox_event) else
      NULL,
    filter_cox_ties = if (family == "cox" && filter_method != "none") filter_cox_ties else NULL,
    outcome_mapping = outcome_mapping,
    prior_input_type = prior_input_type,
    prior_features = if (!is.null(prior_features)) prior_features else NULL,
    prior_feature_weight = if (!is.null(prior_features)) prior_feature_weight else NULL,
    size_prior = size_prior,
    size_gamma = if (size_prior == "stabilized") size_gamma else NULL,
    size_prior_block_weights = if (!is.null(size_prior_details)) {
      size_prior_details$block_weights
    } else NULL,
    size_prior_group_sizes = if (!is.null(size_prior_details)) {
      stats::setNames(
        as.integer(size_prior_details$group_sizes),
        names(size_prior_details$group_sizes)
      )
    } else NULL,
    omics_weights_supplied = if (!is.null(custom_omics_details)) {
      custom_omics_details$supplied_block_weights
    } else NULL,
    omics_weights_normalized = if (!is.null(custom_omics_details)) {
      custom_omics_details$block_weights
    } else NULL,
    prior_sources = prior_sources,
    prior_combination_method = if (!length(prior_sources)) {
      "none"
    } else if (length(prior_sources) == 1L) {
      "single_source_bounded_prior"
    } else {
      "equal_weight_geometric_mean_log_scale_then_recenter_and_bound"
    },
    penalty_factor_scope = "global_static_prior",
    network_prior_mode = network_prior,
    network_strength = if (network_prior %in% c("auto", "custom", "manual")) network_strength else NULL,
    network_min_coverage = if (network_prior %in% c("auto", "custom", "manual")) network_min_coverage else NULL,
    hetionet_method = if (network_prior %in% c("auto", "custom", "manual") && !is.null(network_prior_details)) {
      network_prior_details$hetionet_method
    } else NULL,
    hetionet_disease_id = if (network_prior %in% c("auto", "custom", "manual")) hetionet_disease_id else NULL,
    network_omics_type = if (network_prior %in% c("auto", "custom", "manual") && !is.null(network_prior_details)) {
      network_prior_details$omics_type
    } else NULL,
    network_source_summary = if (network_prior %in% c("auto", "custom", "manual") && !is.null(network_prior_details)) {
      network_prior_details$source_summary
    } else NULL,
    network_block_summary = if (network_prior %in% c("auto", "custom", "manual") && !is.null(network_prior_details)) {
      network_prior_details$block_summary
    } else NULL,
    feature_mapping_summary = if (network_prior %in% c("auto", "custom", "manual") && !is.null(network_prior_details)) {
      network_prior_details$feature_mapping_summary
    } else NULL,
    covariate_columns = if (is.null(covariates)) {
      character()
    } else {
      colnames(covariates)
    },
    covariate_role = if (is.null(covariates)) {
      "none"
    } else {
      "unpenalized_adjustment_not_in_feature_vote"
    }
  )
  public_bootstrap_index_list <- if (isTRUE(keep_bootstrap_indices)) {
    bootstrap_index_list
  } else NULL
  public_bootstrap_cv_foldid <- if (isTRUE(keep_bootstrap_indices) &&
                                    length(bootstrap_diagnostics)) {
    lapply(bootstrap_diagnostics, function(x) x$cv_foldid)
  } else {
    NULL
  }
  finalize_settings <- function(current_settings) {
    current_settings$runtime_minutes <- as.numeric(
      difftime(Sys.time(), sts, units = "min")
    )
    current_settings$selection_method_requested <- selection_method_requested
    current_settings$selection_method_effective <- selection_method
    current_settings$selection_method <- selection_method
    current_settings$frequency_pst_inference_status <- if (
      aggregation == "frequency" && selection_method == "PST"
    ) {
      "exploratory_bh_adjusted_shared_pi_assumption_not_verified"
    } else {
      "not_applicable"
    }
    current_settings$pst_definition <- if (selection_method == "PST") {
      "active_features_shared_binomial_v1"
    } else {
      "not_applicable"
    }
    current_settings$cutoff_fallback_used <- isTRUE(cutoff_fallback_used)
    current_settings$cutoff_fallback_method <- cutoff_fallback_method
    current_settings$cutoff_fallback_reason <- cutoff_fallback_reason
    current_settings$cep_status <- cep_status
    current_settings$cep_elbow_positions <- if (
      selection_method_requested == "CEP" && !isTRUE(cutoff_fallback_used)
    )
      as.integer(cep_elbow_positions) else NULL
    current_settings$cep_chosen_elbow_position <- if (
      selection_method_requested == "CEP" && !isTRUE(cutoff_fallback_used)
    )
      as.integer(cep_chosen_position) else NULL
    current_settings$cep_score_cutoff <- if (
      selection_method_requested == "CEP" && !isTRUE(cutoff_fallback_used)
    )
      as.numeric(cep_score_cutoff) else NULL
    current_settings$kneedle_sensitivity_used <- if (selection_method_requested == "CEP")
      as.numeric(cep_sensitivity_used) else NULL
    current_settings$cep_failure_reason <- if (selection_method_requested == "CEP") {
      if (isTRUE(cutoff_fallback_used)) cutoff_fallback_reason else cep_failure_reason
    } else {
      NULL
    }
    current_settings$cep_panel_size <- if (selection_method_requested == "CEP" && !isTRUE(cutoff_fallback_used))
      length(cep_selected_features) else NULL
    current_settings$p_value_source <- p_value_source
    current_settings$supervised_filter_cv_status <- if (filter_method == "none") {
      "not_applicable"
    } else {
      "exploratory_not_nested_within_cv"
    }
    current_settings$performance_status <- if (filter_method != "none" &&
                                                isTRUE(learner_capabilities$internal_cv)) {
      "exploratory_supervised_filter_not_nested_within_inner_cv"
    } else if (isTRUE(oob_reliability_warning)) {
      "caution_low_oob_reliability"
    } else {
      "no_known_internal_performance_warning"
    }
    current_settings$inference_status <- if (grepl("not_run", p_value_source, fixed = TRUE)) {
      "not_run"
    } else if (selection_method == "PERT") {
      "empirical_outcome_permutation"
    } else if (isTRUE(permutation_calibration)) {
      if (selection_method == "PST") {
        "exploratory_pst_with_empirical_permutation_calibration"
      } else {
        "heuristic_cep_with_empirical_permutation_calibration"
      }
    } else if (selection_method == "PST") {
      "exploratory_not_formally_calibrated"
    } else if (selection_method == "CEP") {
      "heuristic_cutoff_no_p_value"
    } else {
      "not_run"
    }
    current_settings$oob_valid_rate <- oob_valid_rate
    current_settings$model_size_oob_weight_spearman <-
      model_size_oob_weight_spearman
    current_settings$model_size_oob_weight_pearson <-
      model_size_oob_weight_pearson
    if (!is.null(weighted_pst)) {
      current_settings$pst_calibration <- if (aggregation == "oob")
        "half_up_equivalent_count_binomial" else "binomial_selection_count"
      current_settings$pst_pi <- weighted_pst$pi
      current_settings$pst_bootstrap_replicates <- weighted_pst$bootstrap_replicates
    }
    current_settings
  }

  .full_inference_vector <- function(results, column, default = 1,
                                    storage = c("double", "integer")) {
    storage <- match.arg(storage)
    universe <- colnames(mat)
    out <- rep(default, length(universe))
    names(out) <- universe
    if (is.data.frame(results) && nrow(results) &&
        column %in% names(results) && "feature" %in% names(results)) {
      idx <- match(as.character(results$feature), universe)
      keep <- !is.na(idx)
      values <- results[[column]][keep]
      if (storage == "integer") {
        values <- as.integer(values)
      } else {
        values <- as.numeric(values)
      }
      out[idx[keep]] <- values
    }
    if (storage == "integer") as.integer(out) else as.numeric(out)
  }

  .complete_inference <- function(results) {
    universe <- colnames(mat)
    pst <- NULL
    permutation_result <- NULL
    pert <- NULL

    if (selection_method == "PST") {
      if (aggregation == "oob") {
        pst <- list(
          p_value = .full_inference_vector(results, "pst_p_value", 1),
          p_adjust = .full_inference_vector(results, "pst_p_adjust", 1),
          equivalent_count = .full_inference_vector(
            results, "pst_equivalent_count", 0L, storage = "integer"
          ),
          calibration = "half_up_equivalent_count_binomial",
          exploratory = TRUE
        )
      } else {
        pst <- list(
          p_value = .full_inference_vector(results, "pst_p_value", 1),
          p_adjust = .full_inference_vector(results, "pst_p_adjust", 1),
          equivalent_count = .full_inference_vector(
            results, "pst_equivalent_count", 0L, storage = "integer"
          ),
          calibration = "binomial_selection_count",
          exploratory = TRUE
        )
      }
    }

    if (isTRUE(permutation_calibration) &&
        !grepl("not_run", p_value_source, fixed = TRUE)) {
      permutation_result <- list(
        p_value = .full_inference_vector(results, "permutation_p_value", 1),
        p_adjust = .full_inference_vector(results, "permutation_p_adjust", 1),
        max_t_adjust = .full_inference_vector(results, "permutation_max_t_adjust", 1),
        diagnostics = permutation_diagnostics,
        scores = NULL
      )
    }

    if (selection_method == "PERT" &&
        !grepl("not_run", p_value_source, fixed = TRUE)) {
      pert <- list(
        p_value = .full_inference_vector(results, "p_value", 1),
        p_adjust = .full_inference_vector(results, "p_adjust", 1),
        gpd_used = isTRUE(use_gpd),
        scores = NULL
      )
    }

    list(
      feature_universe = universe,
      primary_method = selection_method,
      aggregation = aggregation,
      pst = pst,
      permutation = permutation_result,
      pert = pert
    )
  }

  assemble_result <- function(results, pert_scores = NULL,
                              permutation_scores = NULL) {
    structure(
      list(
        results = results,
        scores = list(
          frequency = frequency_scores,
          oob = weighted_scores,
          oob_selection_rate = if (!is.null(weighted_scores)) {
            weighted_scores / max(1L, fit_valid_count)
          } else NULL
        ),
        bootstrap = list(
          summary = bootstrap_summary,
          diagnostics = public_bootstrap_diagnostics,
          models = public_bootstrap_models,
          indices = public_bootstrap_index_list,
          cv_foldid = public_bootstrap_cv_foldid
        ),
        tuning = list(glmnet_alpha = alpha_tuning),
        inference = {
          inference_full <- .complete_inference(results)
          if (!is.null(inference_full$permutation)) {
            inference_full$permutation$scores <- permutation_scores
          }
          if (!is.null(inference_full$pert)) {
            inference_full$pert$scores <- if (isTRUE(keep_permutation_scores)) pert_scores else NULL
          }
          inference_full
        },
        status = list(
          performance = settings$performance_status,
          inference = settings$inference_status
        ),
        selection = if (selection_method_requested == "CEP" && !isTRUE(cutoff_fallback_used)) list(
          method = "CEP",
          requested_method = "CEP",
          effective_method = "CEP",
          elbow_rule = cep_elbow,
          all_elbow_positions = as.integer(cep_elbow_positions),
          chosen_elbow_position = as.integer(cep_chosen_position),
          score_cutoff = as.numeric(cep_score_cutoff),
          selected_features = as.character(cep_selected_features),
          panel_size = as.integer(length(cep_selected_features)),
          status = cep_status,
          failure_reason = cep_failure_reason,
          fallback_used = FALSE
        ) else if (selection_method_requested == "CEP" && isTRUE(cutoff_fallback_used)) {
          pst_selected <- if ("pst_p_adjust" %in% names(results)) {
            as.character(results$feature[
              is.finite(results$pst_p_adjust) & results$pst_p_adjust <= 0.05
            ])
          } else character()
          list(
            method = "PST",
            requested_method = "CEP",
            effective_method = "PST",
            selected_features = pst_selected,
            panel_size = as.integer(length(pst_selected)),
            status = "CEP_no_elbow_PST_fallback",
            failure_reason = cep_failure_reason,
            fallback_used = TRUE,
            fallback_reason = cutoff_fallback_reason
          )
        } else NULL,
        penalty_factor = penalty_factor,
        network_prior = network_prior_details,
        network_audit = if (!is.null(network_prior_details)) {
          list(
            source_summary = network_prior_details$source_summary,
            block_summary = network_prior_details$block_summary,
            feature_mapping = network_prior_details$feature_mapping,
            feature_mapping_summary = network_prior_details$feature_mapping_summary,
            source_reports = network_prior_details$source_reports
          )
        } else NULL,
        settings = settings
      ),
      class = c("omicsbag_fit", "list")
    )
  }
  if (nrow(bootstrap_summary) > 0) {
    bootstrap_summary$oob_weight <- if (length(weight_distribution) == nrow(bootstrap_summary)) {
      as.numeric(weight_distribution)
    } else {
      NA_real_
    }
  }
  model_size_oob_weight_spearman <- NA_real_
  model_size_oob_weight_pearson <- NA_real_
  oob_valid_rate <- if (nrow(bootstrap_summary) > 0 &&
                        any(!is.na(bootstrap_summary$oob_valid))) {
    mean(bootstrap_summary$oob_valid, na.rm = TRUE)
  } else NA_real_
  oob_reliability_warning <- FALSE
  if (aggregation == "oob" &&
      is.finite(oob_valid_rate) && oob_valid_rate < 0.5) {
    oob_reliability_warning <- TRUE
    warning(
      sprintf(
        "OOB reliability is low (valid bag rate=%.3f); ",
        oob_valid_rate
      ),
      "interpret OOB-weighted scores as unstable and inspect bootstrap diagnostics.",
      call. = FALSE
    )
  }
  settings$oob_reliability_warning <- oob_reliability_warning
  if (!nrow(res.df)) {
    warning("No features with non-zero valid selection frequency were available.", call. = FALSE)
    if (selection_method == "CEP") {
      cep_status <- "no_elbow_pst_fallback"
      cep_failure_reason <- "no_nonzero_selection_scores"
      cep_selected_features <- character()
      cutoff_fallback_used <- TRUE
      cutoff_fallback_method <- "PST"
      cutoff_fallback_reason <- "CEP_no_elbow_empty_score_curve"
      selection_method <- "PST"
      warning(
        "CEP cannot detect an elbow on an empty score curve; automatically switching ",
        "to PST fallback. The resulting panel remains empty unless PST selects a feature.",
        call. = FALSE
      )
    }
    p_value_source <- if (selection_method == "PST") {
      paste0(aggregation, "_pst_fallback_empty")
    } else {
      "not_run_empty_panel"
    }
    if (isTRUE(include_zero_features)) {
      res.df <- .omicsbag_empty_result(
        feature_names = colnames(mat), aggregation = aggregation,
        selection_method = selection_method,
        permutation_calibration = permutation_calibration
      )
    }
    settings <- finalize_settings(settings)
    return(assemble_result(res.df))
  }
  if (aggregation == "oob" && nrow(bootstrap_summary) > 1 &&
      sum(is.finite(bootstrap_summary$model_size) & is.finite(bootstrap_summary$oob_weight)) > 1) {
    keep <- is.finite(bootstrap_summary$model_size) & is.finite(bootstrap_summary$oob_weight)
    model_size_oob_weight_spearman <- suppressWarnings(stats::cor(
      bootstrap_summary$model_size[keep], bootstrap_summary$oob_weight[keep],
      method = "spearman"
    ))
    model_size_oob_weight_pearson <- suppressWarnings(stats::cor(
      bootstrap_summary$model_size[keep], bootstrap_summary$oob_weight[keep],
      method = "pearson"
    ))
  }

  if (isTRUE(permutation_calibration)) {
    if (!is.null(cv_group)) {
      stop(
        "Outcome permutation with cv_group is not supported because unrestricted ",
        "shuffling breaks group/block exchangeability.", call. = FALSE
      )
    }
    if (is.null(bootstrap_index_list)) {
      stop("Permutation calibration requires observed bootstrap indices.", call. = FALSE)
    }
    inform(paste(date(), "", sep=" -- empirical outcome permutation calibration "), '\n')
    observed_score <- if (aggregation == "oob") {
      as.numeric(weighted_scores[colnames(mat)]) / max(1L, fit_valid_count)
    } else {
      as.numeric(frequency_scores[colnames(mat)]) / max(1L, fit_valid_count)
    }
    names(observed_score) <- colnames(mat)
    exceedances <- integer(ncol(mat))
    max_scores <- rep(-Inf, max_permutation_replicates)
    if (isTRUE(keep_permutation_scores)) {
      permutation_scores_internal <- matrix(
        0, nrow=ncol(mat), ncol=max_permutation_replicates,
        dimnames=list(colnames(mat), NULL)
      )
    }
    diagnostics <- vector("list", max_permutation_replicates)
    attempted <- 0L
    valid <- 0L
    needs_more <- function() {
      valid < permutation_replicates ||
        (attempted > 0L && valid / attempted < min_valid_permutation_rate)
    }
    report_every <- max(1, ceiling(permutation_replicates / 10))
    if (verbose) progress("Valid permutations", 0L, permutation_replicates)
    while (needs_more() && attempted < max_permutation_replicates) {
      attempted <- attempted + 1L
      permuted_outcome <- out.mat[sample.int(nrow(out.mat)), , drop=FALSE]
      permuted_result <- tryCatch(
        bagging(
          outcome_data=permuted_outcome,
          index.list.bootonce=bootstrap_index_list,
          calculate_oob=(aggregation == "oob"),
          alpha_value=alpha
        ),
        error=function(e) structure(list(message=conditionMessage(e)),
                                    class="omicsbag_permutation_error")
      )
      failure_reason <- NA_character_
      valid_fit_count <- 0L
      valid_fit_rate <- 0
      perm_score <- NULL
      if (inherits(permuted_result, "omicsbag_permutation_error")) {
        failure_reason <- paste0("bagging_error: ", permuted_result$message)
      } else {
        valid_fit_count <- sum(permuted_result$fit_valid, na.rm=TRUE)
        valid_fit_rate <- valid_fit_count / max(1L, bootstrap_replicates)
        if (is.na(failure_reason) &&
            (valid_fit_count < 1L || valid_fit_rate < min_bootstrap_fit_rate)) {
          failure_reason <- "insufficient_valid_bootstrap_fits"
        }
        if (is.na(failure_reason)) {
          raw <- if (aggregation == "oob") permuted_result$scores else permuted_result$frequency_scores
          perm_score <- as.numeric(raw[colnames(mat)]) / valid_fit_count
          if (length(perm_score) != ncol(mat) || any(!is.finite(perm_score))) {
            failure_reason <- "invalid_permutation_score"
            perm_score <- NULL
          }
        }
      }
      if (!is.null(perm_score)) {
        valid <- valid + 1L
        if (isTRUE(keep_permutation_scores)) permutation_scores_internal[, valid] <- perm_score
        exceedances <- exceedances + as.integer(perm_score >= observed_score)
        max_scores[valid] <- max(perm_score)
      }
      if (verbose && (attempted %% report_every == 0L || !needs_more() ||
                      attempted == max_permutation_replicates)) {
        progress("Valid permutations", valid, permutation_replicates,
                 sprintf(", %d attempted", attempted))
      }
      diagnostics[[attempted]] <- data.frame(
        attempt_id=attempted, valid=!is.null(perm_score),
        failure_reason=failure_reason,
        valid_fit_count=as.integer(valid_fit_count), valid_fit_rate=valid_fit_rate,
        stringsAsFactors=FALSE
      )
    }
    permutation_diagnostics <- do.call(rbind, diagnostics[seq_len(attempted)])
    valid_rate <- valid / max(1L, attempted)
    if (valid < permutation_replicates || valid_rate < min_valid_permutation_rate) {
      stop(sprintf(
        "Permutation calibration produced %d valid replicate(s) in %d attempt(s); required at least %d and a %.1f%% valid rate.",
        valid, attempted, permutation_replicates, 100 * min_valid_permutation_rate
      ), call. = FALSE)
    }
    max_scores <- max_scores[seq_len(valid)]
    if (isTRUE(keep_permutation_scores)) {
      permutation_scores_internal <- permutation_scores_internal[, seq_len(valid), drop=FALSE]
      colnames(permutation_scores_internal) <- paste0("valid_permutation_", seq_len(valid))
    }
    permutation_p <- (1 + exceedances) / (valid + 1)
    permutation_q <- stats::p.adjust(permutation_p, method="BH", n=ncol(mat))
    permutation_max_t <- .permutation_maxT_adjust(observed_score, max_scores)
    names(permutation_p) <- names(permutation_q) <- names(permutation_max_t) <- colnames(mat)
    res.df$permutation_p_value <- as.numeric(permutation_p[res.df$feature])
    res.df$permutation_p_adjust <- as.numeric(permutation_q[res.df$feature])
    res.df$permutation_max_t_adjust <- as.numeric(permutation_max_t[res.df$feature])
    settings$permutation_attempted <- as.integer(attempted)
    settings$permutation_valid <- as.integer(valid)
    settings$permutation_valid_rate <- valid_rate
  }

  if (aggregation == "oob" && selection_method == "PST" && !is.null(weighted_scores)) {
    weighted_est <- .oob_pst(
      weighted_selection_rate = as.numeric(weighted_scores[colnames(mat)]) /
        max(1L, fit_valid_count),
      bootstrap_replicates = fit_valid_count,
      total_features = ncol(mat)
    )
    weighted_pvalue <- weighted_est$pvalue
    weighted_fdr <- stats::p.adjust(weighted_pvalue, method="BH", n=ncol(mat))
    names(weighted_pvalue) <- names(weighted_fdr) <- colnames(mat)
    res.df$pst_p_value <- as.numeric(weighted_pvalue[res.df$feature])
    res.df$pst_p_adjust <- as.numeric(weighted_fdr[res.df$feature])
    res.df$pst_equivalent_count <- as.integer(
      weighted_est$equivalent_count[match(res.df$feature, colnames(mat))]
    )
    weighted_pst <- weighted_est
    p_value_source <- if (isTRUE(permutation_calibration)) "oob_pst+permutation" else "oob_pst"
  }

  if (isTRUE(permutation_calibration) && selection_method != "PST") {
    p_value_source <- paste0(aggregation, "_", tolower(selection_method), "+permutation")
  }

  if (selection_method=="PERT") {
    p_value_source <- "frequency_pert"
    inform(paste(date(), "", sep=" -- permutate index "), '\n')
    if (!is.null(cv_group)) {
      stop("PERT outcome permutation does not support cv_group because unrestricted sample permutation would break group exchangeability. Use ungrouped data or a future block-permutation implementation.",
           call. = FALSE)
    }

    # Derive the observed feature-selection rate from the fitted bagging run.
    # PERT compares selection rates, not raw counts, because a failed
    # bootstrap fit contributes no valid vote.  The same denominator is used
    # for the observed run and every permutation.
    observed_scores <- stats::setNames(as.numeric(res.df$frequency) /
                                  max(1L, fit_valid_count),
                                as.character(res.df$feature))
    if (anyDuplicated(names(observed_scores))) {
      stop("Observed feature names must be unique for permutation inference.",
           call. = FALSE)
    }

    get.permutation <- function(N, attempted_before = 0L, valid_before = 0L) {
      # Each permutation is one global outcome shuffle followed by the same
      # bootstrap index list, preserving dependence among bootstrap votes.
      if (is.null(bootstrap_index_list)) {
        bootstrap_index_list <- lapply(seq_len(bootstrap_replicates), function(i)
          sample.int(nrow(mat), sample_count, replace = bootstrap_replace))
      }
      keep_matrix <- isTRUE(use_gpd) || isTRUE(keep_permutation_scores)
      permuted_scores <- if (keep_matrix) matrix(
        NA_real_, nrow = ncol(mat), ncol = N,
        dimnames = list(colnames(mat), NULL)
      ) else stats::setNames(integer(ncol(mat)), colnames(mat))
      valid_permutation <- logical(N)
      report_permutations <- function(done) {
        progress("PERT valid permutations", valid_before + sum(valid_permutation),
                 permutation_replicates, sprintf(", %d attempted", attempted_before + done))
      }
      report_every <- min(permutation_batch_size, ceiling(N / 10))
      if (verbose && attempted_before == 0L) report_permutations(0L)
      for (i in seq_len(N)) {
        if (verbose && i > 1L && (i - 1L) %% report_every == 0L) {
          report_permutations(i - 1L)
        }
        permuted_outcome <- out.mat[sample.int(nrow(mat)), , drop = FALSE]
        permuted_result <- bagging(
          outcome_data = permuted_outcome,
          index.list.bootonce = bootstrap_index_list,
          calculate_oob = FALSE
        )
        permutation_fit_count <- sum(permuted_result$fit_valid, na.rm = TRUE)
        permutation_fit_rate <- permutation_fit_count / max(1L, bootstrap_replicates)
        if (permutation_fit_rate < min_bootstrap_fit_rate || permutation_fit_count < 1L) {
          next
        }
        valid_permutation[i] <- TRUE
        score <- as.numeric(permuted_result$frequency_scores[colnames(mat)]) /
          permutation_fit_count
        names(score) <- colnames(mat)
        if (keep_matrix) {
          permuted_scores[, i] <- score
        } else {
          hits <- integer(ncol(mat))
          hit_index <- match(names(observed_scores), names(permuted_scores))
          hits[hit_index] <- as.integer(
            score[names(observed_scores)] >= observed_scores
          )
          permuted_scores <- permuted_scores + hits
          names(permuted_scores) <- colnames(mat)
        }
      }
      if (verbose) report_permutations(N)
      list(scores = permuted_scores, n = sum(valid_permutation),
           matrix = keep_matrix, valid_permutation = valid_permutation)
    }

    get.plist <- function(permut.list) {

      if (!isTRUE(permut.list$matrix)) {
        if (permut.list$n < permutation_replicates) {
          return(list(TRUE, NULL, stats::setNames(rep(NA_real_, length(observed_scores)),
                                           names(observed_scores)),
                      stats::setNames(rep("insufficient_valid_permutations",
                                   length(observed_scores)), names(observed_scores)),
                      stats::setNames(rep(FALSE, length(observed_scores)),
                               names(observed_scores))))
        }
        pvalue.list <- stats::setNames(
            (as.numeric(permut.list$scores[names(observed_scores)]) + 1) /
            (permut.list$n + 1), names(observed_scores)
        )
        return(list(FALSE, NULL, pvalue.list,
                    stats::setNames(rep(NA_character_, length(observed_scores)),
                             names(observed_scores)),
                    stats::setNames(rep(FALSE, length(observed_scores)),
                             names(observed_scores))))
      }
      out.df <- as.matrix(permut.list$scores)
      inform(paste(date(), "", sep=" -- getting pvalue "), '\n')

      pvalue.list <- stats::setNames(rep(NA_real_, length(observed_scores)),
                              names(observed_scores))
      fallback_reasons <- stats::setNames(rep(NA_character_, length(observed_scores)),
                                   names(observed_scores))
      gpd_used <- stats::setNames(rep(FALSE, length(observed_scores)),
                           names(observed_scores))
      add.more <- (permut.list$n < permutation_replicates)
      for (i in seq_along(observed_scores)) {
        feature <- names(observed_scores)[i]
        observed.value <- observed_scores[[i]]
        if (!feature %in% rownames(out.df)) {
          stop(sprintf("Permutation scores are missing observed feature '%s'.", feature),
               call. = FALSE)
        }
        temp.values <- as.numeric(out.df[feature, , drop = TRUE])
        temp.values <- temp.values[is.finite(temp.values)]
        if (length(temp.values) < 1L || !is.finite(observed.value)) {
          pvalue.list[[i]] <- NA_real_
          fallback_reasons[[i]] <- "insufficient_valid_permutations"
          next
        }
        empirical.p <- .empirical_permutation_p(temp.values, observed.value)
        p.value <- empirical.p
        tail_fit_ok <- TRUE
        if (use_gpd) {
          gpd_result <- tryCatch({
            tail_p <- .omicsbag_gpd_tail_pvalue(
              temp.values, observed.value, fitting_method = gpd_method,
              min_exceedances = as.integer(gpd_min_exceedances),
              bootstrap_replicates = as.integer(gpd_bootstrap_replicates),
              warning_mode = if (gpd_warning_mode == "individual") "individual" else "none",
              seed = .omicsbag_derive_seed(seed, 910001L, i)
            )
            list(
              p = tail_p,
              fallback = isTRUE(attr(tail_p, "gpd_fallback")),
              used = isTRUE(attr(tail_p, "gpd_used")),
              reason = as.character(attr(tail_p, "gpd_fallback_reason"))
            )
          }, error = function(e) {
            list(p = empirical.p, fallback = TRUE, used = FALSE,
                 reason = "gpd_error")
          })
          p.value <- gpd_result$p
          gpd_used[[i]] <- isTRUE(gpd_result$used)
          if (isTRUE(gpd_result$fallback)) {
            fallback_reasons[[i]] <- gpd_result$reason
            tail_fit_ok <- FALSE
          }
        }
        if (length(p.value) != 1L || !is.finite(p.value) || p.value < 0 || p.value > 1) {
          p.value <- empirical.p
          fallback_reasons[[i]] <- "invalid_tail_probability"
          tail_fit_ok <- FALSE
        }
        pvalue.list[[i]] <- pmin(pmax(as.numeric(p.value), 0), 1)
        # A discrete tie at the observed frequency is an expected reason to
        # use the empirical inclusive tail, not evidence that more
        # permutations will make a continuous GPD fit possible.
        if (!tail_fit_ok &&
            !identical(fallback_reasons[[i]], "discrete_tie_at_observed")) {
          add.more <- TRUE
        }
      }
      return(list(add.more, out.df, pvalue.list, fallback_reasons, gpd_used))
    }

    permut.list <- get.permutation(permutation_replicates)
    judgement <- get.plist(permut.list)
    pert_scores_internal <- judgement[[2]]
    pvalue.list <- judgement[[3]]
    attempted_permutations <- permutation_replicates
    valid_permutations <- permut.list$n
    add.more <- isTRUE(judgement[[1]]) ||
      valid_permutations / max(1L, attempted_permutations) <
        min_valid_permutation_rate
    gpd_fallback_reasons <- judgement[[4]]
    gpd_used_features <- judgement[[5]]
    if (add.more) {
        new.permut.list <- permut.list
      while (add.more && attempted_permutations < max_permutation_replicates) {
        add_n <- min(permutation_batch_size, max_permutation_replicates - attempted_permutations)
        if (add_n < 1L) break
        new.perm <- get.permutation(add_n, attempted_permutations, valid_permutations)
        if (isTRUE(new.permut.list$matrix)) {
          new.permut.list$scores <- cbind(new.permut.list$scores,
                                          new.perm$scores)
        } else {
          # Streaming PERT stores exceedance counts rather than the full
          # permutation matrix; append by addition, not cbind().
          new.permut.list$scores <- new.permut.list$scores + new.perm$scores
        }
        new.permut.list$valid_permutation <- c(
          new.permut.list$valid_permutation,
          new.perm$valid_permutation
        )
        new.permut.list$n <- sum(new.permut.list$valid_permutation)
        attempted_permutations <- attempted_permutations + add_n
        valid_permutations <- new.permut.list$n
        new.judgement <- get.plist(new.permut.list)
        add.more <- isTRUE(new.judgement[[1]]) ||
          valid_permutations / max(1L, attempted_permutations) <
            min_valid_permutation_rate
        pert_scores_internal <- new.judgement[[2]]
        pvalue.list <- new.judgement[[3]]
        gpd_fallback_reasons <- new.judgement[[4]]
        gpd_used_features <- new.judgement[[5]]
      }
    }
    if (valid_permutations < permutation_replicates ||
        valid_permutations / max(1L, attempted_permutations) <
          min_valid_permutation_rate) {
      stop(sprintf(
        "PERT produced too few valid permutations (%d/%d attempted; minimum %d and rate %.1f%%).",
        valid_permutations, attempted_permutations, permutation_replicates,
        100 * min_valid_permutation_rate
      ), call. = FALSE)
    }
    settings$pert_attempted_permutations <- as.integer(attempted_permutations)
    settings$pert_valid_permutations <- as.integer(valid_permutations)
    settings$pert_valid_rate <- valid_permutations /
      max(1L, attempted_permutations)
    if (use_gpd && gpd_warning_mode == "summary" &&
        any(!is.na(gpd_fallback_reasons))) {
      fallback_count <- sum(!is.na(gpd_fallback_reasons))
      warning(
        sprintf(
          "GPD tail fitting fell back to empirical permutation P-values for %d feature(s).",
          fallback_count
        ),
        call. = FALSE
      )
    }
    # Record final (rather than initial) GPD diagnostics after any added
    # permutation batches have completed.
    settings$gpd_fallback_count <- sum(!is.na(gpd_fallback_reasons))
    settings$gpd_fallback_reasons <- table(gpd_fallback_reasons, useNA = "no")
    settings$gpd_used_count <- if (isTRUE(use_gpd)) sum(gpd_used_features) else 0L
    settings$gpd_used_rate <- if (isTRUE(use_gpd) && length(gpd_used_features))
      mean(gpd_used_features) else 0
    inform(paste(date(), "", sep=" -- Pvalue adjusting "), '\n')
    FDR.list <- stats::p.adjust(pvalue.list, method = "BH", n = ncol(mat))
    res.df$p_value <- pvalue.list
    res.df$p_adjust <- FDR.list
    names(res.df$frequency) <- NULL
    rownames(res.df) <- NULL
    res.df <- res.df[order(res.df$frequency, decreasing = TRUE), ]
    inform(paste(date(), "", sep=" -- Done"), '\n')

  } else {  # CEP/PST primary selection; optional empirical permutation is a separate calibration layer.
    inform(paste(date(), "", sep=" -- Applying CEP/PST primary selection rule "), '\n')

    if (selection_method=="CEP"){
      inform("Detecting CEP elbows using VSOLassoBag-compatible operator...", '\n')
      # Detect elbows on the active score using the single VSOLassoBag-compatible
      # CEP operator. The final CEP panel is determined here, not left to downstream
      # benchmark code to infer from a set of elbow markers.
      res.df <- .omicsbag_kneedle(
        res = res.df, sensitivity = kneedle_sensitivity,
        kneedle_auto_relax = kneedle_auto_relax,
        kneedle_relax_factor = kneedle_relax_factor,
        kneedle_min_sensitivity = kneedle_min_sensitivity
      )
      cep_sensitivity_used <- suppressWarnings(as.numeric(
        attr(res.df, "kneedle_sensitivity_used")
      )[1L])
      cep_failure_reason <- attr(res.df, "kneedle_failure_reason")
      if (is.null(cep_failure_reason) || !length(cep_failure_reason)) {
        cep_failure_reason <- NA_character_
      }
      cep_selection <- .omicsbag_cep_selection(res.df, elbow_rule = cep_elbow)
      cep_elbow_positions <- cep_selection$elbow_positions
      if (!length(cep_elbow_positions)) {
        cep_status <- "no_elbow_pst_fallback"
        cep_selected_features <- character()
        cutoff_fallback_used <- TRUE
        cutoff_fallback_method <- "PST"
        cutoff_fallback_reason <- "CEP_no_elbow"
        warning(
          "No CEP elbow point was detected; automatically switching to PST fallback ",
          "to match the VSOLassoBag no-elbow behavior. The returned settings record ",
          "selection_method_requested='CEP' and selection_method_effective='PST'.",
          call. = FALSE
        )
        # Switch only the cutoff operator. The already fitted bootstrap ensemble
        # and active aggregation scores are reused without refitting.
        selection_method <- "PST"
        if (aggregation == "oob") {
          weighted_est <- .oob_pst(
            weighted_selection_rate = as.numeric(weighted_scores[colnames(mat)]) /
              max(1L, fit_valid_count),
            bootstrap_replicates = fit_valid_count,
            total_features = ncol(mat)
          )
          weighted_pvalue <- weighted_est$pvalue
          weighted_fdr <- stats::p.adjust(weighted_pvalue, method="BH", n=ncol(mat))
          names(weighted_pvalue) <- names(weighted_fdr) <- colnames(mat)
          res.df$pst_p_value <- as.numeric(weighted_pvalue[res.df$feature])
          res.df$pst_p_adjust <- as.numeric(weighted_fdr[res.df$feature])
          res.df$pst_equivalent_count <- as.integer(
            weighted_est$equivalent_count[match(res.df$feature, colnames(mat))]
          )
          weighted_pst <- weighted_est
          p_value_source <- if (isTRUE(permutation_calibration)) "oob_pst_fallback+permutation" else "oob_pst_fallback"
        }
      } else {
        cep_status <- "elbow_detected"
        cep_chosen_position <- cep_selection$chosen_position
        cep_score_cutoff <- cep_selection$score_cutoff
        # VSOLassoBag CEP semantics: select the ranked prefix strictly before
        # the chosen elbow.  The elbow feature is the boundary, not a selected
        # feature; score ties after the elbow therefore do not leak into panel.
        cep_selected_features <- cep_selection$selected_features
        if (length(cep_elbow_positions)>5){
          inform("INFO: >5 elbow points detected on curve, may need to use larger kneedle_sensitivity to get a more conservative result; also refer to the 'ObservedFreqCurve' plot for kneedle_sensitivity adjustment.",'\n')
        }
        if (plot != "none") {
          x<-seq_len(nrow(res.df))
          markPoints<-which(res.df$elbow_point=="*")
          gg_cep <- ggplot2::ggplot(res.df) +
                  ggplot2::geom_step(ggplot2::aes(x=x,y=score),color="black",size=0.5)+
                  ggplot2::geom_line(ggplot2::aes(x=x,y=difference),color="red",size=0.5)+
                  ggplot2::geom_step(ggplot2::aes(x=x,y=threshold),color="#6666ff",linetype="twodash",size=0.4)+
                  ggplot2::geom_vline(xintercept=markPoints,color="#0000cc",linetype="dashed",size=0.3) +
                  ggplot2::theme_bw() +
                  ggplot2::theme(axis.text.x  = ggplot2::element_text(angle=45, vjust = 0.9, hjust = 1)) +
                  ggplot2::xlab(if (use_oob_label) {
                    "Variables OOB-weighted score rank\n(black: OOB-weighted score; dashed vertical: elbow point;\nred: difference; dashed blue: threshold)"
                  } else {
                    "Variables frequency rank\n(black: frequency; dashed vertical: elbow point;\nred: difference; dashed blue: threshold)"
                  })+
                  ggplot2::ylab(if (use_oob_label) {
                    "OOB-weighted selection score"
                  } else {
                    "Selection frequency"
                  })
          if (!is.null(plot_file)) {
            .omicsbag_save_pdf(gg_cep, auxiliary_plot_path("ObservedFreqCurve.pdf"))
          } else {
            print(gg_cep)
          }
        }
      }
    }

    if (selection_method=="PST"){
      inform("Using exploratory binomial PST...", '\n')
      # OOB-PST applies the binomial cutoff to equivalent selection counts.
      if (aggregation == "oob") {
        if (is.null(weighted_pvalue)) {
          stop(
            "OOB PST was not calculated from the OOB-weighted selection rate.",
            call. = FALSE
          )
        } else {
          pin <- if (!is.null(weighted_pst)) {
            weighted_pst$pi
          } else if (!is.null(weighted_scores)) {
            mean(as.numeric(weighted_scores[colnames(mat)]), na.rm = TRUE) /
              max(1L, fit_valid_count)
          } else {
            NA_real_
          }
        }
      } else {
        se <- .omicsbag_pst_estimation(
          res.df = data.frame(Frequency = as.integer(res.df$frequency)),
          bootN = fit_valid_count,
          total_features = ncol(mat)
        )
        pvalue.list <- se$pvalue
        pin <- se$pi
        FDR.list <- stats::p.adjust(pvalue.list, method = "BH", n = ncol(mat))
        res.df$pst_p_value <- pvalue.list
        res.df$pst_p_adjust <- FDR.list
        res.df$pst_equivalent_count <- as.integer(res.df$frequency)
        p_value_source <- if (isTRUE(permutation_calibration)) "frequency_pst+permutation" else "frequency_pst"
      }
      if (plot != "none") {
        gg_pst <- ggplot2::ggplot(res.df) +
                ggplot2::geom_histogram(ggplot2::aes(x=score),fill="#ff9999",color="#cc0000")  + ggplot2::geom_text(ggplot2::aes(x=max(score)*0.8,y=nrow(res.df)*0.1,label=paste0("average selection ratio=\n",round(pin,digits=4)))) +
                ggplot2::theme_bw() +
                ggplot2::theme(axis.text.x  = ggplot2::element_text(angle=45, vjust = 0.9, hjust = 1)) +
                ggplot2::xlab(if (use_oob_label) {
                  "OOB-weighted selection score"
                } else {
                  "Observed selection frequency"
                })+ggplot2::ylab("Variables count")
        if (!is.null(plot_file)) {
          .omicsbag_save_pdf(gg_pst, auxiliary_plot_path("ObservedFreqDistribution.pdf"))
        } else {
          print(gg_pst)
        }
      }
      res.df<-res.df[order(res.df$score,decreasing=TRUE),]
    }

    inform(paste(date(), "", sep=" -- Done"), '\n')
  }


  if (isTRUE(include_zero_features)) {
    missing_features <- setdiff(colnames(mat), res.df$feature)
    if (length(missing_features)) {
      zero_rows <- data.frame(
        feature = missing_features,
        frequency = 0L,
        score = 0,
        .feature_index = match(missing_features, colnames(mat)),
        stringsAsFactors = FALSE
      )
      if (aggregation == "oob") {
        zero_rows$score_type <- "oob_weighted"
      } else {
        zero_rows$score_type <- "frequency"
      }
      for (column in setdiff(names(res.df), names(zero_rows))) {
        zero_rows[[column]] <- switch(
          column,
          p_value = 1,
          p_adjust = 1,
          pst_p_value = 1,
          pst_p_adjust = 1,
          pst_equivalent_count = 0L,
          permutation_p_value = 1,
          permutation_p_adjust = 1,
          permutation_max_t_adjust = 1,
          weighted_selection_rate = 0,
          elbow_point = "",
          rank = NA_integer_,
          difference = 0,
          threshold = 0,
          rep(NA, nrow(zero_rows))
        )
      }
      zero_rows <- zero_rows[, names(res.df), drop = FALSE]
      res.df <- rbind(res.df, zero_rows)
    }
  }

  if (plot != "none") {
    plot.df <- res.df[which(!is.na(res.df$score)),]
    if (plot == "all") {
      other.variable<-setdiff(tested_features,res.df$feature)
      empty.df<-as.data.frame(matrix(NA,ncol=ncol(plot.df),nrow=length(other.variable)))
      colnames(empty.df)<-colnames(plot.df)
      empty.df$feature<-other.variable
      empty.df$frequency<-0
      empty.df$score<-0
      plot.df<-rbind(plot.df,empty.df)
    }
    gg <- ggplot2::ggplot(plot.df, ggplot2::aes(stats::reorder(feature, -score), score)) +
        ggplot2::geom_bar(stat = "identity") +
        ggplot2::theme_bw() +
        ggplot2::theme(axis.text.x = ggplot2::element_text(angle=45, vjust = 0.9, hjust = 1)) +
        ggplot2::xlab(label = "Variables") +
        ggplot2::ylab(if (use_oob_label) {
          "OOB-weighted selection score"
        } else {
          "Selection frequency"
        })
      if (nrow(plot.df) >= 30) {
        gg <- gg + ggplot2::theme(axis.text.x = ggplot2::element_blank())
      }
    if (!is.null(plot_file)) {
      .omicsbag_save_pdf(
        gg, plot_file
      )
    } else {
      print(gg)
    }
  }
  settings <- finalize_settings(settings)
  res.df$.feature_index<-NULL
  return(assemble_result(
    res.df,
    pert_scores = pert_scores_internal,
    permutation_scores = permutation_scores_internal
  ))
}


# Build a frequency-view result from an OOB run without refitting bootstrap learners.
# This is the core of aggregation="both": one OOB-capable ensemble fit records
# both ordinary selection counts and OOB-weighted scores, and the same cutoff
# semantics are then applied independently to each score vector.
.omicsbag_frequency_view_from_oob <- function(
    fit, selection_method_requested = c("CEP", "PST"),
    cep_elbow = c("middle", "first", "last"), p_value_cutoff = 0.05) {
  selection_method_requested <- match.arg(selection_method_requested)
  cep_elbow <- match.arg(cep_elbow)
  if (!inherits(fit, "omicsbag_fit")) {
    stop("fit must be an omicsbag_fit generated by the shared OOB-capable ensemble.", call. = FALSE)
  }
  counts <- fit$scores$frequency
  if (is.null(counts) || !length(counts) || is.null(names(counts))) {
    stop("Shared ensemble did not retain frequency scores.", call. = FALSE)
  }
  universe <- names(counts)
  valid_fit_count <- as.integer(fit$settings$valid_fit_count)
  if (!length(valid_fit_count) || is.na(valid_fit_count) || valid_fit_count < 1L) {
    stop("Shared ensemble has no valid bootstrap fits.", call. = FALSE)
  }
  positive <- which(is.finite(counts) & counts > 0)
  result <- data.frame(
    feature = names(counts)[positive],
    frequency = as.integer(counts[positive]),
    score = as.numeric(counts[positive]),
    score_type = rep("frequency", length(positive)),
    stringsAsFactors = FALSE
  )
  requested <- selection_method_requested
  effective <- requested
  fallback_used <- FALSE
  fallback_reason <- NULL
  cep_status <- if (requested == "CEP") "pending" else "not_applicable"
  selection <- NULL
  cep_sensitivity_used <- NA_real_

  apply_frequency_pst <- function(x) {
    if (!nrow(x)) {
      x$pst_p_value <- numeric()
      x$pst_p_adjust <- numeric()
      x$pst_equivalent_count <- integer()
      return(list(results = x, pi = 0))
    }
    est <- .omicsbag_pst_estimation(
      data.frame(Frequency = as.integer(x$frequency)),
      bootN = valid_fit_count,
      total_features = length(universe)
    )
    x$pst_p_value <- as.numeric(est$pvalue)
    x$pst_p_adjust <- stats::p.adjust(est$pvalue, method = "BH", n = length(universe))
    x$pst_equivalent_count <- as.integer(x$frequency)
    list(results = x, pi = est$pi)
  }

  if (requested == "CEP" && nrow(result)) {
    k_sensitivity <- fit$settings$kneedle_sensitivity
    if (is.null(k_sensitivity)) k_sensitivity <- 10
    k_auto_relax <- isTRUE(fit$settings$kneedle_auto_relax)
    k_relax_factor <- fit$settings$kneedle_relax_factor
    if (is.null(k_relax_factor)) k_relax_factor <- 0.5
    k_min_sensitivity <- fit$settings$kneedle_min_sensitivity
    if (is.null(k_min_sensitivity)) k_min_sensitivity <- 0.1
    result <- .omicsbag_kneedle(
      res = result,
      sensitivity = k_sensitivity,
      kneedle_auto_relax = k_auto_relax,
      kneedle_relax_factor = k_relax_factor,
      kneedle_min_sensitivity = k_min_sensitivity
    )
    cep_sensitivity_used <- suppressWarnings(as.numeric(
      attr(result, "kneedle_sensitivity_used")
    )[1L])
    cep_sel <- .omicsbag_cep_selection(result, elbow_rule = cep_elbow)
    if (!length(cep_sel$elbow_positions)) {
      fallback_used <- TRUE
      fallback_reason <- "CEP_no_elbow"
      effective <- "PST"
      cep_status <- "no_elbow_pst_fallback"
      warning(
        "No CEP elbow point was detected for the Frequency branch of aggregation='both'; ",
        "automatically switching that branch to PST fallback.", call. = FALSE
      )
      pst <- apply_frequency_pst(result)
      result <- pst$results
      selected <- as.character(result$feature[
        is.finite(result$pst_p_adjust) & result$pst_p_adjust <= p_value_cutoff
      ])
      selection <- list(
        method = "PST", requested_method = "CEP", effective_method = "PST",
        selected_features = selected, panel_size = as.integer(length(selected)),
        status = "CEP_no_elbow_PST_fallback", fallback_used = TRUE,
        fallback_reason = fallback_reason
      )
    } else {
      cep_status <- "elbow_detected"
      selected <- as.character(cep_sel$selected_features)
      selection <- list(
        method = "CEP", requested_method = "CEP", effective_method = "CEP",
        elbow_rule = cep_elbow,
        all_elbow_positions = as.integer(cep_sel$elbow_positions),
        chosen_elbow_position = as.integer(cep_sel$chosen_position),
        score_cutoff = as.numeric(cep_sel$score_cutoff),
        selected_features = selected, panel_size = as.integer(length(selected)),
        status = cep_status, fallback_used = FALSE
      )
    }
  } else if (requested == "CEP") {
    fallback_used <- TRUE
    fallback_reason <- "CEP_no_elbow_empty_score_curve"
    effective <- "PST"
    cep_status <- "no_elbow_pst_fallback"
    warning(
      "No positive Frequency score was available for CEP in aggregation='both'; ",
      "automatically switching that branch to PST fallback.", call. = FALSE
    )
    pst <- apply_frequency_pst(result)
    result <- pst$results
    selection <- list(
      method = "PST", requested_method = "CEP", effective_method = "PST",
      selected_features = character(), panel_size = 0L,
      status = "CEP_no_elbow_PST_fallback", fallback_used = TRUE,
      fallback_reason = fallback_reason
    )
  } else {
    pst <- apply_frequency_pst(result)
    result <- pst$results
    selected <- as.character(result$feature[
      is.finite(result$pst_p_adjust) & result$pst_p_adjust <= p_value_cutoff
    ])
    selection <- list(
      method = "PST", requested_method = "PST", effective_method = "PST",
      selected_features = selected, panel_size = as.integer(length(selected)),
      status = "pst", fallback_used = FALSE
    )
  }

  p_value_source <- if (effective == "PST") {
    if (nrow(result)) "frequency_pst" else "frequency_pst_fallback_empty"
  } else {
    "none"
  }

  if (isTRUE(fit$settings$include_zero_features)) {
    missing <- setdiff(universe, result$feature)
    if (length(missing)) {
      zero <- data.frame(
        feature = missing, frequency = 0L, score = 0,
        score_type = "frequency", stringsAsFactors = FALSE
      )
      for (nm in setdiff(names(result), names(zero))) {
        zero[[nm]] <- switch(
          nm, pst_p_value = 1, pst_p_adjust = 1,
          pst_equivalent_count = 0L, elbow_point = "",
          difference = 0, threshold = 0, rank = NA_integer_,
          rep(NA, nrow(zero))
        )
      }
      zero <- zero[, names(result), drop = FALSE]
      result <- rbind(result, zero)
    }
  }

  out <- fit
  out$results <- result
  out$scores <- list(frequency = counts, oob = NULL, oob_selection_rate = NULL)
  out$selection <- selection
  out$settings$aggregation <- "frequency"
  out$settings$oob_weight_strategy <- NULL
  out$settings$oob_score_metric <- NULL
  out$settings$oob_multiclass_metric <- NULL
  out$settings$oob_gamma <- NULL
  out$settings$oob_weight_bounds <- NULL
  out$settings$oob_min_class <- NULL
  out$settings$oob_min_event <- NULL
  out$settings$selection_method_requested <- requested
  out$settings$selection_method_effective <- effective
  out$settings$selection_method <- effective
  out$settings$frequency_pst_inference_status <- if (effective == "PST") {
    "exploratory_bh_adjusted_shared_pi_assumption_not_verified"
  } else {
    "not_applicable"
  }
  out$settings$p_value_source <- p_value_source
  out$settings$pst_definition <- if (effective == "PST") {
    "active_features_shared_binomial_v1"
  } else {
    "not_applicable"
  }
  out$settings$cep_panel_size <- if (requested == "CEP" && !fallback_used) {
    as.integer(length(selection$selected_features))
  } else {
    NULL
  }
  out$settings$cep_status <- cep_status
  out$settings$cep_failure_reason <- if (fallback_used) fallback_reason else NULL
  out$settings$cep_elbow_positions <- if (requested == "CEP" &&
                                           !fallback_used) {
    as.integer(selection$all_elbow_positions)
  } else {
    NULL
  }
  out$settings$cep_chosen_elbow_position <- if (requested == "CEP" &&
                                                !fallback_used) {
    selection$chosen_elbow_position
  } else {
    NULL
  }
  out$settings$cep_score_cutoff <- if (requested == "CEP" &&
                                       !fallback_used) {
    selection$score_cutoff
  } else {
    NULL
  }
  out$settings$kneedle_sensitivity_used <- if (requested == "CEP" &&
                                               !is.null(cep_sensitivity_used)) {
    as.numeric(cep_sensitivity_used)
  } else {
    NULL
  }
  out$settings$inference_status <- if (effective == "PST") {
    "exploratory_not_formally_calibrated"
  } else {
    "heuristic_cutoff_no_p_value"
  }
  out$settings$cutoff_fallback_used <- fallback_used
  out$settings$cutoff_fallback_method <- if (fallback_used) "PST" else NULL
  out$settings$cutoff_fallback_reason <- fallback_reason
  out$settings$cep_status <- cep_status
  out$status$inference <- if (effective == "PST") {
    "exploratory_not_formally_calibrated"
  } else {
    "heuristic_cutoff_no_p_value"
  }
  out$inference <- list(
    feature_universe = universe,
    primary_method = effective,
    aggregation = "frequency",
    pst = if (effective == "PST") list(
      p_value = stats::setNames(rep(1, length(universe)), universe),
      p_adjust = stats::setNames(rep(1, length(universe)), universe),
      equivalent_count = stats::setNames(as.integer(counts), universe),
      calibration = "binomial_selection_count", exploratory = TRUE
    ) else NULL,
    permutation = NULL, pert = NULL
  )
  if (effective == "PST" && nrow(result)) {
    ii <- match(result$feature, universe)
    out$inference$pst$p_value[ii] <- result$pst_p_value
    out$inference$pst$p_adjust[ii] <- result$pst_p_adjust
  }
  out
}

#' Print a shared Frequency/OOB OmicsBag fit
#'
#' @param x An object returned by OmicsBag(..., aggregation="both").
#' @param ... Unused.
#' @return x, invisibly.
#' @export
print.omicsbag_both_fit <- function(x, ...) {
  cat("<omicsbag_both_fit>\n")
  cat("  shared bootstrap ensemble:", x$settings$bootstrap_replicates, "bags\n")
  cat("  OOB method:", x$settings$oob_weight_strategy, "\n")
  if (is.null(x$oob)) {
    cat("  branches: frequency (OOB unavailable; Frequency fallback)\n")
  } else {
    cat("  branches: frequency, oob\n")
  }
  invisible(x)
}

#' One-step main function of OmicsBag framework
#'
#' Public bootstrap feature-selection interface for single- and multi-omics
#' data. Its arguments are kept synchronized with the internal implementation.
#'
#' @param data A SummarizedExperiment containing features in rows and samples
#'   in columns.
#' @param outcome Outcome column name(s) in \code{colData(data)}.
#' @return An OmicsBag fit object containing bootstrap results and diagnostics.
#' @export
OmicsBag <- function(data, outcome,
                        family=c("gaussian","binomial","poisson","multinomial","cox","mgaussian"),
                        learner="glmnet",
                        bootstrap_replicates=1000,
                        selection_method=c("CEP", "PST", "PERT"),
                        aggregation=c("frequency", "oob", "both"),
                        cores=1,seed=NULL,
                        bootstrap_replace=TRUE,bootstrap_sample_ratio=1,
                        bootstrap_indices=NULL,
                        covariates=NULL,
                        cep_elbow=c("middle", "first", "last"),
                        kneedle_sensitivity=10,kneedle_auto_relax=TRUE,kneedle_relax_factor=0.5,kneedle_min_sensitivity=0.1,
                        use_gpd=FALSE, gpd_method="mle",permutation_replicates=1000,max_permutation_replicates=2000,permutation_batch_size=100,
                        gpd_min_exceedances=20L,gpd_bootstrap_replicates=200L,
                        verbose=TRUE,
                        nfolds=4,cv_group=NULL,foldid=NULL,
                        plot=c("none", "selected", "all"),plot_file=NULL,
                        filter_method="none",filter_threshold_method="rank",filter_fdr_cutoff=0.05,filter_rank_fraction=0.05,filter_min_features=-Inf,filter_max_features=Inf,
                        filter_cox_ties="efron",
                        oob_weight_strategy=c("raw", "rank", "shrink"),
                        oob_score_metric=c("auc", "brier"),
                        oob_multiclass_metric=c("logloss", "brier", "accuracy"),
                        oob_gamma=0.25,
                        oob_weight_bounds=c(0.75, 1.25),
                        oob_min_class=5,
                        oob_min_event=5,
                        permutation=FALSE,
                        keep_permutation_scores=FALSE,
                        runtime_check=c("warn", "none"),
                        gpd_warning_mode=c("summary", "individual", "none"),
                        prior_features=NULL,
                        prior_feature_weight=1.25,
                        prior_weights=NULL,
                         omics_groups=NULL,
                         size_prior=c("none", "stabilized", "custom"),
                         size_gamma=0.25,
                         omics_weights=NULL,
                        keep_bootstrap_indices=FALSE,
                        keep_bootstrap_models=FALSE,
                        keep_bootstrap_diagnostics=FALSE,
                        include_zero_features=FALSE,
                        positive_class=NULL,
                        cox_event=1,
                        final_prior_bounds=c(0.5, 2),
                        min_bootstrap_fit_rate=0.5,
                        min_valid_permutation_rate=0.5,
                        network_prior=c("none", "auto", "custom", "manual"),
                        omics_type=NULL,
                        network_snapshots=NULL,
                        network_sources=NULL,
                        network_source_weights=NULL,
                        feature_mapping=NULL,
                        annotation_bundle=NULL,
                        custom_sources=NULL,
                        hetionet_disease_id=NULL,
                        network_options=NULL,
                        network_min_coverage=0.05,
                        network_strength=0.25,
                        network_source_error_action=c("warn_exclude", "error")
)
 {
  caller_env <- parent.frame()
  aggregation <- match.arg(aggregation, c("frequency", "oob", "both"))
  size_prior_resolved <- .omicsbag_resolve_size_prior(
    size_prior = size_prior,
    size_gamma = size_gamma,
    size_gamma_supplied = !missing(size_gamma),
    omics_weights = omics_weights
  )
  size_prior <- size_prior_resolved$mode
  size_gamma <- size_prior_resolved$gamma
  oob_weight_strategy <- match.arg(oob_weight_strategy, c("raw", "rank", "shrink"))
  selection_method_resolved <- match.arg(selection_method, c("CEP", "PST", "PERT"))

  call <- match.call(expand.dots = FALSE)
  call[[1L]] <- quote(.OmicsBag_single)
  # Evaluate the internal implementation in an environment that preserves
  # caller-supplied symbols while explicitly providing the non-exported
  # helper. eval.parent() cannot resolve .OmicsBag_single from a package
  # namespace when OmicsBag() is called from user code or a vignette.
  eval_single <- function(expr) {
    eval_env <- new.env(parent = caller_env)
    assign(".OmicsBag_single", .OmicsBag_single, envir = eval_env)
    eval(expr, envir = eval_env)
  }

  if (!identical(aggregation, "both")) {
    call$aggregation <- aggregation
    if (identical(aggregation, "oob")) {
      call$oob_weight_strategy <- oob_weight_strategy
    }
    return(eval_single(call))
  }

  if (identical(selection_method_resolved, "PERT")) {
    stop(
      "aggregation='both' supports CEP or PST, not PERT. PERT remains available ",
      "for aggregation='frequency' as a separate run.", call. = FALSE
    )
  }
  if (isTRUE(permutation)) {
    stop(
      "aggregation='both' currently requires permutation=FALSE because a shared ",
      "observed ensemble cannot provide two aggregation-specific permutation nulls ",
      "without additional learner refitting.", call. = FALSE
    )
  }

  # One OOB-capable bootstrap ensemble is sufficient: the worker records both
  # ordinary selection counts and OOB-weighted scores from exactly the same bags.
  call$aggregation <- "oob"
  call$oob_weight_strategy <- oob_weight_strategy
  oob_fit <- eval_single(call)
  if (isTRUE(oob_fit$settings$aggregation_fallback_used)) {
    oob_fit$settings$aggregation_requested <- "both"
    return(structure(
      list(
        frequency = oob_fit,
        oob = NULL,
        shared = list(
          bootstrap = oob_fit$bootstrap,
          tuning = oob_fit$tuning,
          penalty_factor = oob_fit$penalty_factor,
          network_prior = oob_fit$network_prior,
          network_audit = oob_fit$network_audit
        ),
        settings = list(
          aggregation = "both",
          aggregation_effective = "frequency",
          aggregation_fallback_used = TRUE,
          aggregation_fallback_reason = "no_positive_oob_weight",
          bootstrap_replicates = oob_fit$settings$bootstrap_replicates,
          shared_bootstrap = TRUE,
          shared_bootstrap_indices = TRUE,
          oob_weight_strategy = oob_weight_strategy,
          selection_method_requested = selection_method_resolved,
          frequency_selection_method_effective =
            oob_fit$settings$selection_method_effective,
          oob_selection_method_effective = NULL,
          learner_fit_multiplier_vs_single = 1
        )
      ),
      class = c("omicsbag_both_fit", "list")
    ))
  }
  cep_elbow_resolved <- if (identical(selection_method_resolved, "CEP")) {
    match.arg(cep_elbow, c("middle", "first", "last"))
  } else {
    "middle"
  }
  freq_fit <- .omicsbag_frequency_view_from_oob(
    oob_fit,
    selection_method_requested = selection_method_resolved,
    cep_elbow = cep_elbow_resolved,
    p_value_cutoff = 0.05
  )
  oob_fit$settings$aggregation_requested <- "both"
  freq_fit$settings$aggregation_requested <- "both"
  structure(
    list(
      frequency = freq_fit,
      oob = oob_fit,
      shared = list(
        bootstrap = oob_fit$bootstrap,
        tuning = oob_fit$tuning,
        penalty_factor = oob_fit$penalty_factor,
        network_prior = oob_fit$network_prior,
        network_audit = oob_fit$network_audit
      ),
      settings = list(
        aggregation = "both",
        bootstrap_replicates = oob_fit$settings$bootstrap_replicates,
        shared_bootstrap = TRUE,
        shared_bootstrap_indices = TRUE,
        oob_weight_strategy = oob_weight_strategy,
        selection_method_requested = selection_method_resolved,
        frequency_selection_method_effective = freq_fit$settings$selection_method_effective,
        oob_selection_method_effective = oob_fit$settings$selection_method_effective,
        learner_fit_multiplier_vs_single = 1
      )
    ),
    class = c("omicsbag_both_fit", "list")
  )
}
