# Assay-aware network-prior construction for OmicsBag.
#
# The auto layer is deliberately rule based and outcome independent. It
# selects compatible knowledge sources by omics type, assigns equal weight to
# distinct evidence classes, and divides each class weight equally among the
# retained sources in that class.  Missing or low-coverage sources are removed
# before weights are recomputed, so unavailable databases do not consume weight.

.OMICS_NETWORK_SOURCE_ALIASES <- c(
  STRING = "STRING", KEGG = "KEGG", REACTOME = "Reactome",
  HETIONET = "Hetionet", SIGNOR = "SIGNOR", TARGETSCAN = "TargetScan"
)

.omicsbag_normalize_network_source <- function(x) {
  if (!is.character(x) || !length(x) || anyNA(x) || any(!nzchar(x))) {
    stop("Network source names must be non-empty character values.", call. = FALSE)
  }
  key <- toupper(gsub("[^A-Za-z0-9]", "", x))
  known <- .OMICS_NETWORK_SOURCE_ALIASES[key]
  out <- as.character(known)
  unknown <- is.na(out)
  out[unknown] <- x[unknown]
  out
}

.omicsbag_normalize_omics_type <- function(x) {
  if (!is.character(x) || !length(x) || anyNA(x) || any(!nzchar(x))) {
    stop("omics_type must contain non-empty character values.", call. = FALSE)
  }
  key <- toupper(gsub("[^A-Za-z0-9]", "", x))
  aliases <- c(
    RNA = "RNA", RNASEQ = "RNA", TRANSCRIPTOME = "RNA",
    TRANSCRIPTOMICS = "RNA", GENEEXPRESSION = "RNA",
    PROT = "PROTEIN", PROTEIN = "PROTEIN", PROTEOMICS = "PROTEIN",
    RPPA = "PROTEIN",
    PHOS = "PHOSPHOPROTEIN", PHOSPHO = "PHOSPHOPROTEIN", PHOSPHOPROTEIN = "PHOSPHOPROTEIN",
    PHOSPHOPROTEOMICS = "PHOSPHOPROTEIN",
    MIRNA = "MIRNA", MICRORNA = "MIRNA",
    METH = "METHYLATION", METHYLATION = "METHYLATION",
    DNAMETHYLATION = "METHYLATION",
    CNV = "CNV", CNA = "CNV", COPYNUMBER = "CNV", COPYNUMBERALTERATION = "CNV",
    MUT = "MUTATION", MUTATION = "MUTATION", SNV = "MUTATION",
    METAB = "METABOLOMICS", METABOLITE = "METABOLOMICS", METABOLOMICS = "METABOLOMICS"
  )
  resolved <- as.character(aliases[key])
  resolved[is.na(resolved)] <- toupper(x[is.na(resolved)])
  resolved
}

.omicsbag_network_profile <- function(omics_type) {
  omics_type <- .omicsbag_normalize_omics_type(omics_type)[1L]
  # Public defaults deliberately omit Hetionet. Disease-specific Hetionet DWPC
  # is appended only when hetionet_disease_id is explicitly supplied.
  profile <- switch(
    omics_type,
    RNA = data.frame(
      source = c("STRING", "Reactome"),
      evidence_class = c("interaction", "pathway"),
      stringsAsFactors = FALSE
    ),
    PROTEIN = data.frame(
      source = c("STRING", "SIGNOR", "Reactome"),
      evidence_class = c("interaction", "signaling", "pathway"),
      stringsAsFactors = FALSE
    ),
    PHOSPHOPROTEIN = data.frame(
      source = c("SIGNOR", "STRING"),
      evidence_class = c("signaling", "interaction"),
      stringsAsFactors = FALSE
    ),
    # No TargetScan snapshot is bundled in the public data package. Users may
    # still select TargetScan explicitly in manual mode with their own files.
    MIRNA = data.frame(source = character(), evidence_class = character(),
                       stringsAsFactors = FALSE),
    METHYLATION = data.frame(
      source = c("STRING", "Reactome"),
      evidence_class = c("interaction", "pathway"),
      stringsAsFactors = FALSE
    ),
    CNV = data.frame(
      source = c("STRING", "Reactome"),
      evidence_class = c("interaction", "pathway"),
      stringsAsFactors = FALSE
    ),
    MUTATION = data.frame(
      source = c("STRING", "Reactome"),
      evidence_class = c("interaction", "pathway"),
      stringsAsFactors = FALSE
    ),
    data.frame(source = character(), evidence_class = character(),
               stringsAsFactors = FALSE)
  )
  if (nrow(profile)) {
    profile$omics_type <- rep(omics_type, nrow(profile))
    classes <- unique(profile$evidence_class)
    default_weight <- numeric(nrow(profile))
    for (class in classes) {
      idx <- which(profile$evidence_class == class)
      default_weight[idx] <- (1 / length(classes)) / length(idx)
    }
    profile$default_weight <- default_weight
  } else {
    profile$omics_type <- character()
    profile$default_weight <- numeric()
  }
  profile
}

#' Inspect the default automatic network profile
#'
#' Returns the outcome-independent source/evidence-class preset used by
#' the internal network-prior engine for one omics type. These presets are
#' engineering defaults, not claims that any database has a biologically
#' optimal fixed percentage.
#'
#' @param omics_type Omics type such as \code{"RNA"}, \code{"PROTEIN"},
#'   \code{"PHOSPHOPROTEIN"}, \code{"MIRNA"}, \code{"METHYLATION"},
#'   \code{"CNV"}, or \code{"MUTATION"}. Metabolomics has no default
#'   network prior. Hetionet is not part of any default profile.
#' @return A data.frame with source, evidence class, canonical omics type, and
#'   the default evidence-class-equal source weight before availability/coverage filtering.
#' @export
omicsbag_network_defaults <- function(omics_type) {
  .omicsbag_network_profile(omics_type)
}

.omicsbag_hetionet_compatible_type <- function(omics_type) {
  .omicsbag_normalize_omics_type(omics_type)[1L] %in%
    c("RNA", "PROTEIN", "PHOSPHOPROTEIN", "METHYLATION", "CNV", "MUTATION")
}

.omicsbag_align_network_groups <- function(feature_names, omics_groups = NULL,
                                            omics_type = NULL) {
  if (!is.character(feature_names) || !length(feature_names) || anyNA(feature_names) ||
      any(!nzchar(feature_names)) || anyDuplicated(feature_names)) {
    stop("feature_names must contain unique, non-empty feature names.", call. = FALSE)
  }
  if (is.null(omics_groups)) {
    if (is.null(omics_type) || length(omics_type) != 1L || !is.null(names(omics_type))) {
      stop(
        "A network prior requires one omics_type for a single-omics matrix, ",
        "or omics_groups for an integrated multi-omics matrix.", call. = FALSE
      )
    }
    canonical <- .omicsbag_normalize_omics_type(omics_type)[1L]
    groups <- stats::setNames(rep(canonical, length(feature_names)), feature_names)
    type_map <- stats::setNames(canonical, canonical)
    return(list(groups = groups, type_map = type_map))
  }
  if (!is.character(omics_groups) && !is.factor(omics_groups)) {
    stop("omics_groups must be character or factor.", call. = FALSE)
  }
  groups <- as.character(omics_groups)
  if (!is.null(names(omics_groups))) {
    if (anyNA(names(omics_groups)) || any(!nzchar(names(omics_groups))) ||
        anyDuplicated(names(omics_groups)) ||
        !setequal(names(omics_groups), feature_names)) {
      stop("Named omics_groups must uniquely and exactly cover feature_names.",
           call. = FALSE)
    }
    groups <- groups[match(feature_names, names(omics_groups))]
  } else if (length(groups) != length(feature_names)) {
    stop("omics_groups must have one value per feature.", call. = FALSE)
  }
  if (anyNA(groups) || any(!nzchar(groups))) {
    stop("omics_groups must not contain missing or empty labels.", call. = FALSE)
  }
  names(groups) <- feature_names
  block_names <- unique(groups)
  if (is.null(omics_type)) {
    inferred <- .omicsbag_normalize_omics_type(block_names)
    type_map <- stats::setNames(inferred, block_names)
  } else {
    if (length(omics_type) == 1L && length(block_names) == 1L &&
        is.null(names(omics_type))) {
      type_map <- stats::setNames(.omicsbag_normalize_omics_type(omics_type), block_names)
    } else {
      if (!is.character(omics_type) || is.null(names(omics_type)) ||
          anyNA(names(omics_type)) || any(!nzchar(names(omics_type))) ||
          anyDuplicated(names(omics_type)) ||
          !setequal(names(omics_type), block_names)) {
        stop(
          "For multi-omics data, omics_type must be NULL (infer from group labels) ",
          "or a named character vector with one type for every omics_groups label.",
          call. = FALSE
        )
      }
      type_map <- stats::setNames(
        .omicsbag_normalize_omics_type(omics_type[block_names]), block_names
      )
    }
  }
  list(groups = groups, type_map = type_map)
}

.omicsbag_normalize_snapshot_dirs <- function(network_snapshots) {
  # NULL means: use packaged human snapshots when available. A named explicit
  # configuration overrides only its named sources, so an installed public
  # data package can supply STRING while a user supplies a KEGG directory.
  if (is.null(network_snapshots)) return(.omicsbag_builtin_network_snapshots())
  # An empty list is equivalent to no local snapshots. Let the caller produce
  # the more informative source-availability error for manual built-in modes.
  if (is.list(network_snapshots) && !length(network_snapshots)) return(list())
  if (is.character(network_snapshots) && !is.null(names(network_snapshots))) {
    network_snapshots <- as.list(network_snapshots)
  }
  if (!is.list(network_snapshots) || is.null(names(network_snapshots)) ||
      anyNA(names(network_snapshots)) || any(!nzchar(names(network_snapshots))) ||
      anyDuplicated(toupper(names(network_snapshots)))) {
    stop("network_snapshots must be a uniquely named list/vector of source directories.",
         call. = FALSE)
  }
  canonical <- .omicsbag_normalize_network_source(names(network_snapshots))
  if (anyDuplicated(canonical)) {
    stop("network_snapshots contains duplicate source aliases.", call. = FALSE)
  }
  builtins <- unname(.OMICS_NETWORK_SOURCE_ALIASES)
  unknown <- setdiff(canonical, builtins)
  if (length(unknown)) {
    stop(
      "network_snapshots accepts built-in source names only; unknown source(s): ",
      paste(unknown, collapse = ", "), ". Put custom prior-source inputs in custom_sources.",
      call. = FALSE
    )
  }
  overrides <- network_snapshots
  names(overrides) <- canonical
  for (nm in names(overrides)) {
    value <- overrides[[nm]]
    if (!is.character(value) || length(value) != 1L || is.na(value) || !nzchar(value)) {
      stop("network_snapshots[['", nm, "']] must be one non-empty directory path.",
           call. = FALSE)
    }
    if (!dir.exists(value)) {
      stop("network_snapshots[['", nm, "']] directory does not exist: ", value,
           call. = FALSE)
    }
  }
  bundled <- .omicsbag_builtin_network_snapshots()
  utils::modifyList(bundled, overrides)
}

.omicsbag_resolve_source_options <- function(network_options, source) {
  if (is.null(network_options)) return(list())
  if (!is.list(network_options) || is.null(names(network_options)) ||
      anyNA(names(network_options)) || any(!nzchar(names(network_options)))) {
    stop("network_options must be a named list keyed by source.", call. = FALSE)
  }
  names(network_options) <- .omicsbag_normalize_network_source(names(network_options))
  if (anyDuplicated(names(network_options))) {
    stop("network_options contains duplicate source aliases.", call. = FALSE)
  }
  if (!source %in% names(network_options)) return(list())
  options <- network_options[[source]]
  if (is.null(options)) return(list())
  if (!is.list(options) || (length(options) && is.null(names(options)))) {
    stop("Each network_options entry must be a named list.", call. = FALSE)
  }
  reserved <- intersect(
    names(options),
    c("feature_names", "feature_ids", "strength", "lower", "upper",
      "return_report", "snapshot_dir", "hetionet_dir", "interactions",
      "mode", "disease_id")
  )
  if (length(reserved)) {
    stop(
      "network_options[['", source, "']] may not override: ",
      paste(reserved, collapse = ", "), call. = FALSE
    )
  }
  options
}

.omicsbag_extract_network_coverage <- function(report) {
  # Coverage gates are defined on the model-feature level.  Specialized
  # adapters (notably METH) may also retain target-level diagnostics, so the
  # explicit feature-level field must take precedence here.
  fields <- c("feature_level_coverage", "evidence_coverage",
              "network_support_coverage", "id_coverage")
  for (field in fields) {
    value <- report[[field]]
    if (is.numeric(value) && length(value) == 1L && is.finite(value)) {
      return(as.numeric(value))
    }
  }
  NA_real_
}

.omicsbag_resolve_network_sources <- function(network_sources, block, omics_type,
                                              default_sources) {
  if (is.null(network_sources)) return(default_sources)
  if (is.character(network_sources)) {
    return(unique(.omicsbag_normalize_network_source(network_sources)))
  }
  if (!is.list(network_sources) || is.null(names(network_sources))) {
    stop("network_sources must be NULL, a character vector, or a named list.",
         call. = FALSE)
  }
  if (block %in% names(network_sources)) {
    value <- network_sources[[block]]
  } else if (omics_type %in% names(network_sources)) {
    value <- network_sources[[omics_type]]
  } else {
    return(default_sources)
  }
  if (!is.character(value) || anyNA(value) || any(!nzchar(value))) {
    stop("Each network_sources entry must be a character vector.", call. = FALSE)
  }
  unique(.omicsbag_normalize_network_source(value))
}

.omicsbag_resolve_manual_source_weights <- function(network_source_weights,
                                                    block, omics_type, sources) {
  if (is.null(network_source_weights)) {
    stop("network_mode='manual' requires network_source_weights.", call. = FALSE)
  }
  value <- network_source_weights
  if (is.list(network_source_weights)) {
    if (is.null(names(network_source_weights))) {
      stop("List network_source_weights must be named by omics group/type.", call. = FALSE)
    }
    if (block %in% names(network_source_weights)) {
      value <- network_source_weights[[block]]
    } else if (omics_type %in% names(network_source_weights)) {
      value <- network_source_weights[[omics_type]]
    } else {
      stop("No manual network_source_weights supplied for block '", block, "'.",
           call. = FALSE)
    }
  }
  if (!is.numeric(value) || is.null(names(value)) || anyNA(value) ||
      any(!is.finite(value)) || any(value <= 0) || anyNA(names(value)) ||
      any(!nzchar(names(value))) || anyDuplicated(names(value))) {
    stop("Manual network_source_weights must be a named finite strictly positive vector.",
         call. = FALSE)
  }
  names(value) <- .omicsbag_normalize_network_source(names(value))
  if (anyDuplicated(names(value))) {
    stop("Manual network_source_weights contains duplicate source aliases.",
         call. = FALSE)
  }
  missing <- setdiff(sources, names(value))
  if (length(missing)) {
    stop("Manual network_source_weights is missing source(s): ",
         paste(missing, collapse = ", "), call. = FALSE)
  }
  extra <- setdiff(names(value), sources)
  if (length(extra)) {
    stop("Manual network_source_weights contains unused source(s): ",
         paste(extra, collapse = ", "), call. = FALSE)
  }
  out <- value[sources]
  if (sum(out) <= 0) {
    stop("Manual source weights for a block must have positive total weight.",
         call. = FALSE)
  }
  out / sum(out)
}

.omicsbag_compute_source_weights <- function(sources, evidence_class,
                                             network_mode,
                                             network_source_weights,
                                             block, omics_type) {
  if (!length(sources)) return(numeric())
  if (network_mode == "manual") {
    return(.omicsbag_resolve_manual_source_weights(
      network_source_weights, block, omics_type, sources
    ))
  }
  classes <- unique(evidence_class)
  out <- stats::setNames(numeric(length(sources)), sources)
  for (class in classes) {
    members <- which(evidence_class == class)
    out[members] <- (1 / length(classes)) / length(members)
  }
  out / sum(out)
}

.omicsbag_validate_custom_sources <- function(custom_sources) {
  if (is.null(custom_sources)) return(list())
  if (!is.list(custom_sources) || is.null(names(custom_sources)) ||
      anyNA(names(custom_sources)) || any(!nzchar(names(custom_sources))) ||
      anyDuplicated(names(custom_sources))) {
    stop("custom_sources must be a uniquely named list.", call. = FALSE)
  }
  builtins <- unname(.OMICS_NETWORK_SOURCE_ALIASES)
  if (length(intersect(toupper(names(custom_sources)), toupper(builtins)))) {
    stop("custom_sources names may not reuse built-in source names.", call. = FALSE)
  }
  reserved_combine_names <- c(
    "weights", "normalize", "rebound", "final_lower", "final_upper"
  )
  conflicting <- intersect(names(custom_sources), reserved_combine_names)
  if (length(conflicting)) {
    stop(
      "custom_sources names may not use reserved prior-combination names: ",
      paste(conflicting, collapse = ", "), ".", call. = FALSE
    )
  }
  for (name in names(custom_sources)) {
    definition <- custom_sources[[name]]
    if (inherits(definition, "omicsbag_custom_source")) {
      custom_sources[[name]] <- definition
      next
    }
    if (!is.list(definition)) {
      stop("custom_sources[['", name, "']] must be an omicsbag_custom_source or a source-definition list.",
           call. = FALSE)
    }
    if (is.null(definition$data) || is.null(definition$evidence_type)) {
      stop("custom_sources[['", name, "']] must contain data and evidence_type.",
           call. = FALSE)
    }
    if (identical(as.character(definition$evidence_type)[1L], "regulatory_score") &&
        is.null(definition$score_direction)) {
      stop("custom_sources[['", name, "']] regulatory_score evidence requires explicit score_direction.",
           call. = FALSE)
    }
    allowed <- c(
      "data", "evidence_type", "evidence_class", "id_type", "omics_type", "omics_groups",
      "format", "json_key", "header", "delimiter", "columns", "score_direction", "direction",
      "edge_mode", "duplicate_action", "self_loop_action", "centrality_alpha"
    )
    unknown <- setdiff(names(definition), allowed)
    if (length(unknown)) {
      stop("custom_sources[['", name, "']] has unsupported field(s): ",
           paste(unknown, collapse = ", "), ".", call. = FALSE)
    }
    defaults <- list(
      evidence_class = NULL, id_type = "target_id", omics_type = NULL, omics_groups = NULL,
      format = "auto", json_key = NULL, header = TRUE, delimiter = NULL, columns = NULL,
      score_direction = "higher", direction = "both", edge_mode = "undirected",
      duplicate_action = "max", self_loop_action = "drop", centrality_alpha = 0.5
    )
    args <- utils::modifyList(defaults, definition)
    custom_sources[[name]] <- do.call(omicsbag_custom_source, args)
  }
  custom_sources
}

.omicsbag_custom_source_applies <- function(definition, block, omics_type) {
  group_ok <- is.null(definition$omics_groups) || block %in% definition$omics_groups
  type_ok <- is.null(definition$omics_type) || omics_type %in% definition$omics_type
  group_ok && type_ok
}

.omicsbag_builtin_source_result <- function(source, feature_names, feature_ids,
                                            snapshot_dir, strength, lower, upper,
                                            hetionet_disease_id,
                                            duplicate_canonical_action,
                                            options) {
  common <- list(
    feature_names = feature_names,
    feature_ids = feature_ids,
    strength = strength,
    lower = lower,
    upper = upper,
    return_report = TRUE,
    duplicate_canonical_action = duplicate_canonical_action
  )
  if (!"feature_id_pattern" %in% names(options)) {
    common$feature_id_pattern <- "^.*::"
  }
  if (source == "Hetionet") {
    if (is.null(hetionet_disease_id)) {
      stop("Hetionet DWPC prior requires hetionet_disease_id.", call. = FALSE)
    }
    args <- common
    args$hetionet_dir <- snapshot_dir
    args$disease_id <- hetionet_disease_id
    args <- utils::modifyList(args, options)
    return(do.call(get_hetionet_prior, args))
  }
  fun <- switch(
    source,
    STRING = get_string_snapshot_prior,
    KEGG = get_kegg_snapshot_prior,
    Reactome = get_reactome_snapshot_prior,
    SIGNOR = get_signor_snapshot_prior,
    TargetScan = get_targetscan_snapshot_prior,
    stop("Unknown built-in network source: ", source, call. = FALSE)
  )
  args <- common
  args$snapshot_dir <- snapshot_dir
  args <- utils::modifyList(args, options)
  do.call(fun, args)
}

.omicsbag_custom_source_result <- function(source, definition, feature_names,
                                           feature_ids, strength, lower, upper,
                                           duplicate_canonical_action) {
  common <- list(
    feature_names = feature_names,
    feature_ids = feature_ids,
    strength = strength,
    lower = lower,
    upper = upper,
    return_report = TRUE,
    duplicate_canonical_action = duplicate_canonical_action
  )
  result <- switch(
    definition$evidence_type,
    interaction = do.call(get_network_prior, c(common, list(
      interactions = definition$data,
      source_col = "source_id", target_col = "target_id",
      weight_col = if ("weight" %in% names(definition$data)) "weight" else NULL,
      direction = definition$direction,
      edge_mode = definition$edge_mode,
      duplicate_action = definition$duplicate_action,
      self_loop_action = definition$self_loop_action,
      centrality_alpha = definition$centrality_alpha
    ))),
    pathway = do.call(get_pathway_prior, c(common, list(
      memberships = definition$data,
      feature_col = "feature_id", set_col = "set_id"
    ))),
    regulatory_score = do.call(get_regulatory_score_prior, c(common, list(
      regulatory_scores = definition$data,
      regulator_col = "regulator_id", target_col = "target_id", score_col = "score",
      score_direction = definition$score_direction
    ))),
    feature_score = do.call(get_feature_score_prior, c(common, list(
      feature_scores = definition$data,
      feature_col = "feature_id", score_col = "score",
      score_direction = definition$score_direction,
      duplicate_action = definition$duplicate_action
    ))),
    stop("Unsupported custom evidence_type: ", definition$evidence_type, call. = FALSE)
  )
  result$report$source <- source
  result$report$evidence_type <- definition$evidence_type
  result$report$evidence_class <- definition$evidence_class
  result$report$input_format <- definition$input_format
  result
}

#' Build an assay-aware network prior
#'
#' Constructs a feature-level network prior for either a single-omics matrix or
#' an early-integrated multi-omics matrix. Built-in sources use published
#' evidence-score definitions where suitable (Opsahl weighted centrality, PADOG
#' pathway specificity, TargetScan context++, and disease-specific Hetionet DWPC)
#' and then share one bounded rank-to-prior transform. For multi-omics input, each
#' \code{omics_groups} block is processed separately and its prior is written
#' back to the corresponding prefixed features. In \code{network_mode="auto"},
#' retained evidence classes receive equal total weight and databases within one
#' class split that class weight equally. This outcome-independent rule is fixed
#' internally and is not exposed as a separate weighting option.
#'
#' Hetionet is disease-specific and opt-in. It is not part of any default
#' profile. When an exact \code{hetionet_disease_id} is supplied, Hetionet is
#' appended only to compatible gene-level omics blocks and DWPC scoring is used.
#' Generic source--target connectivity is not used as a generic node-importance
#' score; Hetionet remains restricted to explicit disease-specific scoring.
#'
#' @param feature_names Unique model feature names.
#' @param omics_groups Optional feature-to-omics block assignment.  The named
#'   vector returned by \code{integrate_omics_data()} can be used directly.
#' @param omics_type For one block, one omics type.  For multi-omics input it
#'   may be NULL when block labels are recognizable (for example RNA/PROT), or
#'   a named vector mapping each block label to a canonical type.
#' @param network_snapshots Named list/vector of local snapshot directories for
#'   built-in sources: STRING, KEGG, Reactome, Hetionet, SIGNOR, TargetScan.
#'   NULL discovers human snapshots from the optional OmicsBagNetworkData package
#'   when present. Explicitly supplied directories are used as supplied.
#'   Missing sources are excluded and the remaining weights are recomputed.
#' @param network_mode \code{"auto"} uses the fixed human built-in profiles;
#'   \code{"custom"} uses all applicable \code{custom_sources} and combines
#'   retained evidence classes outcome-independently; \code{"manual"} requires
#'   explicit \code{network_sources} and \code{network_source_weights}.
#' @param network_sources Manual source selection. A character vector applies
#'   to every block; a named list can specify sources per block or omics type.
#' @param network_source_weights Manual source weights. May be one named vector
#'   or a named list keyed by omics group/type. Required in manual mode.
#' @param feature_mapping Optional standardized feature mapping data.frame or TSV/TXT/CSV/JSON/JSONL
#'   path with columns feature_id, omics_type, target_id and optional
#'   target_id_type. Missing mappings are resolved from the bundled human
#'   annotation when possible. One-to-many mappings are supported and source
#'   scores are averaged back to the model feature.
#' @param annotation_bundle Optional OmicsBag annotation-bundle directory or a
#'   loaded object from \code{load_annotation_bundle()}. NULL uses the bundled
#'   human annotation.
#' @param custom_sources Optional uniquely named list of user-supplied prior
#'   sources created by \code{omicsbag_custom_source()}, or equivalent lists
#'   containing \code{data} and \code{evidence_type}. Supported evidence types
#'   are interaction, pathway, regulatory_score, and feature_score. Data may be a
#'   data.frame or TSV/TXT/CSV/JSON/JSONL file. Optional \code{omics_type} or
#'   \code{omics_groups} restricts where a source is used.
#' @param hetionet_disease_id Optional exact Hetionet disease node ID.  Free-text
#'   disease names are intentionally not resolved automatically.
#' @param network_options Optional named list of source-specific constructor
#'   options, for example \code{list(STRING=list(score_threshold=900))}.
#' @param network_cache_dir Optional writable directory for cached METH gene-level
#'   source results. Cache files are keyed by source, snapshot, target IDs, and
#'   scoring parameters; NULL disables disk caching.
#' @param network_min_coverage Minimum retained evidence coverage in [0,1].
#'   Sources below the threshold are excluded before combination. Default 0.05.
#' @param strength Network-prior strength passed to each source constructor.
#' @param lower,upper Final network-prior bounds.
#' @param source_error_action Whether a built-in source construction error is
#'   reported and excluded (\code{"warn_exclude"}, default) or stops the run.
#'   Explicit custom-source errors and explicit Hetionet disease-mode errors
#'   always stop.
#' @param return_report Return weights plus block/source diagnostics.
#' @return Named feature-level prior weights, or a diagnostic list when
#'   \code{return_report=TRUE}.
#' @noRd
# Methylation has many assay probes but built-in network sources are
# gene-level. Score each distinct network target once, then broadcast the
# mean target score back to probes. This preserves probe -> gene -> network
# semantics while avoiding repeated scoring for every 450K probe.
.omicsbag_methylation_source_result <- function(source_map, block_features,
                                                scorer, cache_dir = NULL,
                                                cache_key = NULL,
                                                precomputed_file = "",
                                                strength = 0.25, lower = 0.75,
                                                upper = 4/3) {
  target_ids <- unique(source_map$source_id)
  expanded_features <- paste0("__OMICSBAG_METH_TARGET__", seq_along(target_ids))
  names(target_ids) <- expanded_features
  cache_file <- NULL
  if (!is.null(cache_dir) && nzchar(cache_dir) && !is.null(cache_key)) {
    cache_file <- file.path(cache_dir, paste0(cache_key, ".rds"))
  }
  raw_result <- if (nzchar(precomputed_file) && file.exists(precomputed_file)) {
    cached_scores <- utils::read.delim(precomputed_file, stringsAsFactors=FALSE, check.names=FALSE)
    score <- as.numeric(cached_scores$source_score[match(unname(target_ids), cached_scores$source_id)])
    names(score) <- expanded_features
    if (!any(is.finite(score))) scorer(expanded_features, target_ids) else {
      list(scores = score, weights = score, report = list())
    }
  } else if (!is.null(cache_file) && file.exists(cache_file)) {
    cached <- tryCatch(readRDS(cache_file), error = function(e) NULL)
    if (is.list(cached) && identical(cached$target_ids, unname(target_ids)) &&
        identical(names(cached$weights), expanded_features)) {
      cached$result
    } else scorer(expanded_features, target_ids)
  } else scorer(expanded_features, target_ids)
  if (!is.null(cache_file) && !file.exists(cache_file)) {
    saveRDS(list(target_ids = unname(target_ids), weights = raw_result$weights,
                 result = raw_result), cache_file, compress = TRUE)
  }
  target_scores <- raw_result$weights[expanded_features]
  probe_scores <- stats::setNames(rep(1, length(block_features)), block_features)
  feature_has_score <- stats::setNames(rep(FALSE, length(block_features)), block_features)
  for (feature in unique(source_map$feature_id)) {
    ids <- unique(source_map$source_id[source_map$feature_id == feature])
    vals <- target_scores[match(ids, target_ids)]
    vals <- vals[is.finite(vals)]
    if (length(vals)) {
      probe_scores[feature] <- mean(vals)
      feature_has_score[feature] <- TRUE
    }
  }
  # Aggregate raw evidence at feature level before applying the nonlinear
  # bounded prior transform. Missing evidence remains NA and never becomes
  # coverage merely because its final neutral weight is one.
  feature_scores <- stats::setNames(rep(NA_real_, length(block_features)), block_features)
  for (feature in unique(source_map$feature_id)) {
    ids <- unique(source_map$source_id[source_map$feature_id == feature])
    vals <- raw_result$scores[match(ids, target_ids)]
    vals <- vals[is.finite(vals)]
    if (length(vals)) feature_scores[feature] <- mean(vals)
  }
  transformed <- bounded_prior_weights(feature_scores, block_features, strength,
                                       lower, upper, TRUE)
  raw_result$scores <- feature_scores
  raw_result$weights <- transformed$weights
  raw_result$mapping <- do.call(rbind, lapply(block_features, function(feature) {
    ids <- unique(source_map$source_id[source_map$feature_id == feature])
    has_mapping <- length(ids) > 0L
    ids <- if (has_mapping) ids else NA_character_
    raw <- unname(as.numeric(raw_result$scores[match(ids, target_ids)]))
    data.frame(feature = feature, source_id = ids,
               mapping_present = has_mapping, evidence_present = is.finite(raw),
               source_score_raw = raw,
               source_score_aggregated = unname(feature_scores[[feature]]),
               prior_weight = unname(raw_result$weights[[feature]]),
               stringsAsFactors = FALSE)
  }))
  raw_result$report$features <- length(block_features)
  raw_result$report$mapped <- sum(is.finite(feature_scores))
  raw_result$report$unmapped <- sum(!is.finite(feature_scores))
  raw_result$report$feature_level_coverage <- if (length(block_features)) {
    mean(is.finite(feature_scores))
  } else 0
  raw_result$report$network_support_coverage <- raw_result$report$feature_level_coverage
  raw_result$report$evidence_coverage <- raw_result$report$feature_level_coverage
  raw_result$report$methylation_target_cache <- TRUE
  raw_result$report$methylation_unique_targets <- length(target_ids)
  raw_result$report$methylation_probe_features <- length(block_features)
  raw_result$report$methylation_cache_file <- if (is.null(cache_file)) NA_character_ else basename(cache_file)
  raw_result$report$precomputed_source_score <- nzchar(precomputed_file) && file.exists(precomputed_file)
  raw_result
}

.omicsbag_precomputed_source_result <- function(source_map, block_features,
                                                precomputed_file, strength,
                                                lower, upper) {
  cache <- utils::read.delim(precomputed_file, stringsAsFactors=FALSE, check.names=FALSE)
  required <- c("source_id", "source_score")
  if (!all(required %in% names(cache))) stop("Precomputed source score cache is missing required columns.")
  target_ids <- unique(source_map$source_id)
  scores <- as.numeric(cache$source_score[match(target_ids, cache$source_id)])
  names(scores) <- target_ids
  if (!any(is.finite(scores))) stop("Precomputed source score cache has no matching targets.")
  target_features <- paste0("__OMICSBAG_CACHE_TARGET__", seq_along(target_ids))
  names(scores) <- target_features
  target_result <- list(scores = scores, weights = scores, report = list())
  feature_scores <- stats::setNames(rep(NA_real_, length(block_features)), block_features)
  for (feature in unique(source_map$feature_id)) {
    ids <- unique(source_map$source_id[source_map$feature_id == feature])
    vals <- target_result$scores[match(ids, target_ids)]
    vals <- vals[is.finite(vals)]
    if (length(vals)) {
      feature_scores[feature] <- mean(vals)
    }
  }
  transformed <- bounded_prior_weights(feature_scores, block_features, strength,
                                       lower, upper, TRUE)
  target_result$scores <- feature_scores
  target_result$weights <- transformed$weights
  target_result$mapping <- do.call(rbind, lapply(block_features, function(feature) {
    ids <- unique(source_map$source_id[source_map$feature_id == feature])
    has_mapping <- length(ids) > 0L
    ids <- if (has_mapping) ids else NA_character_
    raw <- unname(as.numeric(target_result$scores[match(ids, target_ids)]))
    data.frame(feature = feature, source_id = ids,
               mapping_present = has_mapping, evidence_present = is.finite(raw),
               source_score_raw = raw,
               source_score_aggregated = unname(feature_scores[[feature]]),
               prior_weight = unname(target_result$weights[[feature]]),
               stringsAsFactors = FALSE)
  }))
  target_result$report$features <- length(block_features)
  target_result$report$mapped <- sum(is.finite(feature_scores))
  target_result$report$unmapped <- sum(!is.finite(feature_scores))
  target_result$report$feature_level_coverage <- if (length(block_features)) {
    mean(is.finite(feature_scores))
  } else 0
  target_result$report$network_support_coverage <- target_result$report$feature_level_coverage
  target_result$report$evidence_coverage <- target_result$report$feature_level_coverage
  target_result$report$precomputed_source_score <- TRUE
  target_result$report$precomputed_cache_file <- basename(precomputed_file)
  target_result$report$precomputed_unique_targets <- length(target_ids)
  target_result
}

.omicsbag_network_cache_key <- function(source, block_type, target_ids,
                                        snapshot_dir, strength, lower, upper,
                                        options) {
  payload <- list(source=source, omics_type=block_type, target_ids=unname(target_ids),
                  snapshot_dir=normalizePath(snapshot_dir, winslash="/", mustWork=FALSE),
                  strength=strength, lower=lower, upper=upper, options=options)
  if (requireNamespace("digest", quietly=TRUE)) {
    return(paste0(source, "_", digest::digest(payload, algo="sha256", serialize=TRUE)))
  }
  NULL
}

#' Build an assay-aware network prior
#'
#' Constructs outcome-independent network priors for supplied feature names.
#' Explicit snapshots and source-specific options bypass bundled precomputed
#' scores and trigger source-level recalculation.
#'
#' @param feature_names Unique model feature names.
#' @param omics_groups Optional feature-to-omics block assignment.
#' @param omics_type Optional assay type for a single block.
#' @param network_snapshots Optional named local snapshot directories.
#' @param network_mode One of \code{"auto"}, \code{"custom"}, or
#'   \code{"manual"}.
#' @param network_sources Optional explicit source selection.
#' @param network_source_weights Optional manual source weights.
#' @param feature_mapping Optional feature-to-target mapping.
#' @param annotation_bundle Optional annotation bundle.
#' @param custom_sources Optional user-supplied prior sources.
#' @param hetionet_disease_id Optional exact Hetionet disease identifier.
#' @param network_options Optional source-specific options.
#' @param network_cache_dir Optional writable disk-cache directory for
#' recalculated results. Cache keys include the normalized snapshot path and
#' scoring options; supplied snapshot directories must be treated as immutable.
#' @param network_min_coverage Minimum source coverage.
#' @param strength Prior strength.
#' @param lower,upper Final prior bounds.
#' @param source_error_action Whether source errors are excluded or stop.
#' @param return_report Whether to return diagnostics.
#' @return A named prior-weight vector, or diagnostics plus weights when
#'   \code{return_report=TRUE}.
#' @noRd
build_omics_network_prior <- function(
    feature_names,
    omics_groups = NULL,
    omics_type = NULL,
    network_snapshots = NULL,
    network_mode = c("auto", "custom", "manual"),
    network_sources = NULL,
    network_source_weights = NULL,
    feature_mapping = NULL,
    annotation_bundle = NULL,
    custom_sources = NULL,
    hetionet_disease_id = NULL,
    network_options = NULL,
    network_cache_dir = NULL,
    network_min_coverage = 0.05,
    strength = 0.25,
    lower = 0.75,
    upper = 4/3,
    source_error_action = c("warn_exclude", "error"),
    return_report = FALSE) {
  network_mode <- match.arg(network_mode)
  source_error_action <- match.arg(source_error_action)
  if (!is.null(network_cache_dir)) {
    if (!is.character(network_cache_dir) || length(network_cache_dir) != 1L ||
        is.na(network_cache_dir) || !nzchar(network_cache_dir)) {
      stop("network_cache_dir must be NULL or one non-empty writable directory.", call.=FALSE)
    }
    if (!dir.exists(network_cache_dir) && !dir.create(network_cache_dir, recursive=TRUE, showWarnings=FALSE)) {
      stop("network_cache_dir could not be created.", call.=FALSE)
    }
  }
  if (network_mode == "auto") {
    if (!is.null(network_sources) || !is.null(network_source_weights) ||
        !is.null(custom_sources)) {
      stop(
        "network_mode='auto' uses the fixed default network profiles (built-in sources). ",
        "Use network_mode='custom' for custom_sources or network_mode='manual' ",
        "for explicit source selection/weights.", call. = FALSE
      )
    }
  } else if (network_mode == "custom") {
    if (is.null(custom_sources) || !length(custom_sources)) {
      stop("network_mode='custom' requires custom_sources.", call. = FALSE)
    }
    if (!is.null(network_sources) || !is.null(network_source_weights)) {
      stop("network_mode='custom' automatically uses applicable custom_sources; ",
           "do not also supply network_sources/network_source_weights. Use manual mode for explicit weights.",
           call. = FALSE)
    }
  } else {
    if (is.null(network_sources)) {
      stop("network_mode='manual' requires network_sources.", call. = FALSE)
    }
    if (is.null(network_source_weights)) {
      stop("network_mode='manual' requires network_source_weights.", call. = FALSE)
    }
  }
  if (!is.numeric(network_min_coverage) || length(network_min_coverage) != 1L ||
      !is.finite(network_min_coverage) || network_min_coverage < 0 ||
      network_min_coverage > 1) {
    stop("network_min_coverage must be one number in [0,1].", call. = FALSE)
  }
  if (!is.numeric(strength) || length(strength) != 1L || !is.finite(strength) ||
      strength < 0 || strength > 20) {
    stop("strength must be one finite number between zero and 20.", call. = FALSE)
  }
  if (!is.numeric(lower) || length(lower) != 1L || !is.finite(lower) ||
      !is.numeric(upper) || length(upper) != 1L || !is.finite(upper) ||
      lower <= 0 || lower >= 1 || upper <= 1 || lower >= upper) {
    stop("lower and upper must satisfy 0 < lower < 1 < upper.", call. = FALSE)
  }
  if (!is.logical(return_report) || length(return_report) != 1L || is.na(return_report)) {
    stop("return_report must be TRUE or FALSE.", call. = FALSE)
  }
  if (network_mode == "custom") {
    if (!is.null(network_snapshots) || !is.null(network_options) ||
        !is.null(hetionet_disease_id)) {
      stop("network_mode='custom' accepts custom_sources only; built-in snapshot/options/Hetionet arguments are not used. ",
           "Use auto/manual mode for built-in sources.", call. = FALSE)
    }
  }
  snapshots <- .omicsbag_normalize_snapshot_dirs(network_snapshots)
  custom_sources <- .omicsbag_validate_custom_sources(custom_sources)
  aligned <- .omicsbag_align_network_groups(feature_names, omics_groups, omics_type)
  groups <- aligned$groups
  type_map <- aligned$type_map
  block_names <- unique(unname(groups))
  # Custom sources with an explicit feature_mapping do not need the optional
  # bundled annotation package. Automatic mode still loads it here.
  annotation <- if (network_mode == "custom" &&
                    !is.null(feature_mapping) && is.null(annotation_bundle)) {
    NULL
  } else if (inherits(annotation_bundle, "omicsbag_annotation_bundle")) {
    annotation_bundle
  } else {
    load_annotation_bundle(annotation_bundle)
  }
  resolved_feature_mapping <- resolve_feature_mapping(
    feature_names = feature_names, omics_groups = groups,
    feature_mapping = feature_mapping, annotation_bundle = annotation,
    warn_unmapped = FALSE
  )
  if (!is.null(network_options)) {
    if (!is.list(network_options) || is.null(names(network_options)) ||
        anyNA(names(network_options)) || any(!nzchar(names(network_options)))) {
      stop("network_options must be a named list keyed by built-in source.",
           call. = FALSE)
    }
    option_names <- .omicsbag_normalize_network_source(names(network_options))
    unknown_options <- setdiff(option_names, unname(.OMICS_NETWORK_SOURCE_ALIASES))
    if (length(unknown_options)) {
      stop("network_options contains unknown/non-built-in source(s): ",
           paste(unknown_options, collapse = ", "), ".", call. = FALSE)
    }
  }
  if (is.list(network_sources) && !is.null(network_sources)) {
    source_keys <- names(network_sources)
    if (is.null(source_keys) || anyNA(source_keys) || any(!nzchar(source_keys)) ||
        anyDuplicated(source_keys)) {
      stop("List network_sources must have unique non-empty block/type names.",
           call. = FALSE)
    }
    valid_keys <- unique(c(block_names, unname(type_map)))
    unknown_keys <- setdiff(source_keys, valid_keys)
    if (length(unknown_keys)) {
      stop("network_sources contains key(s) that match no omics block/type: ",
           paste(unknown_keys, collapse = ", "), ".", call. = FALSE)
    }
  }
  if (is.list(network_source_weights) && !is.null(network_source_weights)) {
    weight_keys <- names(network_source_weights)
    if (is.null(weight_keys) || anyNA(weight_keys) || any(!nzchar(weight_keys)) ||
        anyDuplicated(weight_keys)) {
      stop("List network_source_weights must have unique non-empty block/type names.",
           call. = FALSE)
    }
    valid_keys <- unique(c(block_names, unname(type_map)))
    unknown_keys <- setdiff(weight_keys, valid_keys)
    if (length(unknown_keys)) {
      stop("network_source_weights contains key(s) that match no omics block/type: ",
           paste(unknown_keys, collapse = ", "), ".", call. = FALSE)
    }
  }
  if (network_mode == "manual" && !is.null(hetionet_disease_id)) {
    manual_source_values <- if (is.list(network_sources)) {
      unlist(network_sources, use.names = FALSE)
    } else {
      network_sources
    }
    manual_source_values <- unique(.omicsbag_normalize_network_source(manual_source_values))
    if (!"Hetionet" %in% manual_source_values) {
      stop(
        "hetionet_disease_id was supplied in manual mode but Hetionet is not ",
        "present in network_sources.", call. = FALSE
      )
    }
  }

  full_weights <- stats::setNames(rep(1, length(feature_names)), feature_names)
  source_rows <- list()
  block_rows <- list()
  source_reports <- list()
  retained_total <- 0L

  builtins <- unname(.OMICS_NETWORK_SOURCE_ALIASES)
  for (block in block_names) {
    block_features <- names(groups)[groups == block]
    block_type <- unname(type_map[block])
    profile <- .omicsbag_network_profile(block_type)
    default_sources <- profile$source
    if (network_mode == "auto") {
      requested_sources <- default_sources
      if (!is.null(hetionet_disease_id) && .omicsbag_hetionet_compatible_type(block_type)) {
        requested_sources <- c(requested_sources, "Hetionet")
      }
    } else if (network_mode == "custom") {
      requested_sources <- names(custom_sources)
    } else {
      requested_sources <- .omicsbag_resolve_network_sources(
        network_sources, block, block_type, character()
      )
    }
    requested_sources <- if (length(requested_sources)) {
      unique(.omicsbag_normalize_network_source(requested_sources))
    } else {
      character()
    }

    if (!length(requested_sources)) {
      if (network_mode == "auto" && identical(block_type, "MIRNA")) {
        stop(
          "Automatic miRNA network annotation is unavailable because the public ",
          "OmicsBagNetworkData package does not bundle TargetScan. Supply a ",
          "TargetScan snapshot with network_prior='manual', network_sources='TargetScan', ",
          "and network_source_weights, or use network_prior='none'.",
          call. = FALSE
        )
      }
      block_rows[[length(block_rows) + 1L]] <- data.frame(
        block = block, omics_type = block_type, requested_sources = 0L,
        retained_sources = 0L, status = "no_default_network_for_omics_type",
        stringsAsFactors = FALSE
      )
      next
    }

    source_results <- list()
    source_classes <- character()
    for (source in requested_sources) {
      is_builtin <- source %in% builtins
      is_custom <- source %in% names(custom_sources)
      if (is_custom && !.omicsbag_custom_source_applies(
          custom_sources[[source]], block, block_type)) {
        source_rows[[length(source_rows) + 1L]] <- data.frame(
          block = block, omics_type = block_type, source = source,
          evidence_class = custom_sources[[source]]$evidence_class,
          coverage = NA_real_, status = "not_applicable_to_block",
          effective_weight = 0, stringsAsFactors = FALSE
        )
        next
      }
      if (!is_builtin && !is_custom) {
        stop("Unknown prior source '", source, "' requested for block '",
             block, "'. Use a built-in source or define it in custom_sources.",
             call. = FALSE)
      }
      annotation_tax_id <- if (is.null(annotation)) NA_character_ else if ("tax_id" %in% names(annotation$manifest))
        as.character(annotation$manifest[["tax_id"]]) else NA_character_
      if (is_builtin && !is.na(annotation_tax_id) && annotation_tax_id != "9606") {
        stop(
          "Built-in OmicsBag network-source adapters are currently validated for human annotation (tax_id 9606). ",
          "For other organisms, use species-matched custom_sources with feature_mapping or a custom annotation bundle.",
          call. = FALSE
        )
      }
      if (is_builtin && source == "Hetionet" && is.null(hetionet_disease_id)) {
        stop(
          "Hetionet is disease-specific only. Supply an exact hetionet_disease_id ",
          "or remove Hetionet from network_sources.",
          call. = FALSE
        )
      }
      if (is_builtin && source == "Hetionet" &&
          !.omicsbag_hetionet_compatible_type(block_type)) {
        stop(
          "Hetionet DWPC is only supported for gene-level omics blocks ",
          "(RNA, protein/RPPA, phosphoprotein with gene mapping, methylation ",
          "with gene mapping, CNV, or mutation). It is not supported for '",
          block_type, "'.", call. = FALSE
        )
      }
      if (is_builtin) {
        if (!source %in% names(snapshots) || !dir.exists(snapshots[[source]])) {
          if (network_mode == "manual") {
            stop(
              "Manual prior source '", source, "' has no readable snapshot ",
              "directory.", call. = FALSE
            )
          }
          if (source == "Hetionet" && !is.null(hetionet_disease_id)) {
            stop(
              "hetionet_disease_id was supplied but no readable Hetionet snapshot ",
              "directory is configured.", call. = FALSE
            )
          }
          source_rows[[length(source_rows) + 1L]] <- data.frame(
            block = block, omics_type = block_type, source = source,
            evidence_class = if (source == "Hetionet") {
              "disease"
            } else {
              class_match <- profile$evidence_class[match(source, profile$source)]
              if (length(class_match) && !is.na(class_match)) class_match else
                switch(source, STRING="interaction", KEGG="pathway",
                       Reactome="pathway", SIGNOR="signaling",
                       TargetScan="regulatory", "other")
            },
            coverage = NA_real_, status = "missing_snapshot",
            effective_weight = 0, stringsAsFactors = FALSE
          )
          next
        }
      }

      evidence_class <- if (is_custom) {
        custom_sources[[source]]$evidence_class
      } else if (source == "Hetionet") {
        "disease"
      } else {
        class_match <- profile$evidence_class[match(source, profile$source)]
        if (length(class_match) && !is.na(class_match)) class_match else
          switch(source, STRING="interaction", KEGG="pathway",
                 Reactome="pathway", SIGNOR="signaling",
                 TargetScan="regulatory", "other")
      }

      block_mapping <- resolved_feature_mapping[
        resolved_feature_mapping$feature_id %in% block_features, , drop = FALSE
      ]
      source_map <- .omicsbag_source_feature_mapping(
        block_mapping, source, annotation,
        if (is_custom) custom_sources[[source]] else NULL
      )
      if (!nrow(source_map) && block_type == "METHYLATION" && is_builtin) {
        source_rows[[length(source_rows) + 1L]] <- data.frame(
          block = block, omics_type = block_type, source = source,
          evidence_class = evidence_class, coverage = NA_real_,
          status = "requires_methylation_to_gene_mapping",
          effective_weight = 0, stringsAsFactors = FALSE
        )
        next
      }
      cache_key <- if (identical(block_type, "METHYLATION") && is_builtin &&
                       !is.null(network_cache_dir)) {
        cache_options <- .omicsbag_resolve_source_options(network_options, source)
        .omicsbag_network_cache_key(
          source, block_type, source_map$source_id, snapshots[[source]],
          strength, lower, upper, cache_options
        )
      } else NULL
      source_options_override <- !is.null(network_options) &&
        source %in% .omicsbag_normalize_network_source(names(network_options))
      use_precomputed_cache <- is_builtin && network_mode == "auto" &&
        is.null(network_snapshots) && !source_options_override
      precomputed_file <- if (use_precomputed_cache) {
        .omicsbag_precomputed_prior_file(source)
      } else ""
      expansion <- .omicsbag_expand_source_mapping(block_features, source_map)
      expanded_features <- expansion$expanded_feature
      source_ids <- stats::setNames(expansion$source_id, expanded_features)
      # Expansion makes one-to-many assay-feature mappings explicit. Duplicate
      # canonical IDs are allowed at this temporary link level and are averaged
      # back to one model feature after source scoring.
      duplicate_action <- "allow"

      score_targets <- function(score_features, score_ids) {
        if (is_custom) {
          .omicsbag_custom_source_result(
            source, custom_sources[[source]], score_features, score_ids,
            strength, lower, upper, duplicate_action
          )
        } else {
          options <- .omicsbag_resolve_source_options(network_options, source)
          .omicsbag_builtin_source_result(
            source, score_features, score_ids, snapshots[[source]],
            strength, lower, upper, hetionet_disease_id,
            duplicate_action, options
          )
        }
      }
      result <- tryCatch({
        if (is_builtin && nzchar(precomputed_file) && nrow(source_map)) {
          cached_result <- tryCatch(.omicsbag_precomputed_source_result(
            source_map, block_features, precomputed_file,
            strength, lower, upper
          ), error = function(e) e)
          if (inherits(cached_result, "error") &&
              grepl("no matching targets", conditionMessage(cached_result),
                    fixed = TRUE)) {
            # A bundled cache is an optimization, not a second scoring
            # definition.  If an older or partial cache has no target for a
            # block, score the same immutable snapshot through the raw
            # adapter instead of excluding the source.
            raw_result <- score_targets(expanded_features, source_ids)
            raw_result <- .omicsbag_aggregate_mapped_source_result(
              raw_result, expansion, block_features, strength, lower, upper
            )
            raw_result$report$precomputed_cache_fallback <-
              "cache_no_matching_targets"
            raw_result$report$precomputed_cache_file <- basename(precomputed_file)
            raw_result
          } else if (inherits(cached_result, "error")) {
            stop(cached_result)
          } else {
            cached_result
          }
        } else if (identical(block_type, "METHYLATION") && nrow(source_map)) {
          .omicsbag_methylation_source_result(
            source_map, block_features, score_targets,
            cache_dir = network_cache_dir, cache_key = cache_key,
            precomputed_file = precomputed_file,
            strength = strength, lower = lower, upper = upper
          )
        } else {
          raw_result <- score_targets(expanded_features, source_ids)
          .omicsbag_aggregate_mapped_source_result(
            raw_result, expansion, block_features, strength, lower, upper
          )
        }
      }, error = function(e) e)
      if (inherits(result, "error")) {
        explicit_hetionet_disease <- source == "Hetionet" && !is.null(hetionet_disease_id)
        fatal <- network_mode == "manual" || is_custom || source_error_action == "error" || explicit_hetionet_disease
        if (fatal) {
          stop("Prior source '", source, "' failed for block '", block,
               "': ", conditionMessage(result), call. = FALSE)
        }
        warning("Excluding network source '", source, "' for block '", block,
                "': ", conditionMessage(result), call. = FALSE)
        source_rows[[length(source_rows) + 1L]] <- data.frame(
          block = block, omics_type = block_type, source = source,
          evidence_class = evidence_class, coverage = NA_real_,
          status = paste0("source_error: ", conditionMessage(result)),
          effective_weight = 0, stringsAsFactors = FALSE
        )
        next
      }

      coverage <- .omicsbag_extract_network_coverage(result$report)
      if (is.finite(coverage) && coverage < network_min_coverage) {
        if (network_mode == "manual") {
          stop(
            "Manual prior source '", source, "' coverage (",
            signif(coverage, 4), ") is below network_min_coverage=",
            network_min_coverage, ".", call. = FALSE
          )
        }
        if (network_mode == "custom") {
          warning("Excluding custom source '", source, "' for block '", block,
                  "' because coverage=", signif(coverage, 4),
                  " is below network_min_coverage=", network_min_coverage, ".",
                  call. = FALSE)
        }
        source_rows[[length(source_rows) + 1L]] <- data.frame(
          block = block, omics_type = block_type, source = source,
          evidence_class = evidence_class, coverage = coverage,
          status = "excluded_low_coverage", effective_weight = 0,
          stringsAsFactors = FALSE
        )
        next
      }
      source_results[[source]] <- result$weights
      source_classes[source] <- evidence_class
      source_reports[[paste(block, source, sep = "::")]] <- result$report
      source_rows[[length(source_rows) + 1L]] <- data.frame(
        block = block, omics_type = block_type, source = source,
        evidence_class = evidence_class, coverage = coverage,
        status = "retained", effective_weight = NA_real_,
        stringsAsFactors = FALSE
      )
    }

    retained_sources <- names(source_results)
    if (!length(retained_sources)) {
      block_rows[[length(block_rows) + 1L]] <- data.frame(
        block = block, omics_type = block_type,
        requested_sources = length(requested_sources), retained_sources = 0L,
        status = "no_retained_network_source", stringsAsFactors = FALSE
      )
      next
    }
    effective_weights <- .omicsbag_compute_source_weights(
      retained_sources, unname(source_classes[retained_sources]),
      network_mode, network_source_weights, block, block_type
    )
    if (any(!is.finite(effective_weights)) || any(effective_weights <= 0)) {
      stop("Network source combination produced invalid non-positive weights for block '",
           block, "'.", call. = FALSE)
    }
    effective_weights <- effective_weights / sum(effective_weights)

    if (length(retained_sources) == 1L) {
      block_prior <- source_results[[retained_sources[1L]]]
    } else {
      args <- c(
        source_results[retained_sources],
        list(weights = unname(effective_weights), normalize = FALSE,
             rebound = TRUE, final_lower = lower, final_upper = upper)
      )
      block_prior <- do.call(combine_prior_weights, args)
    }
    block_prior <- block_prior[block_features]
    full_weights[block_features] <- block_prior
    retained_total <- retained_total + length(retained_sources)

    for (source in retained_sources) {
      for (i in seq_along(source_rows)) {
        row <- source_rows[[i]]
        if (identical(row$block, block) && identical(row$source, source) &&
            identical(row$status, "retained")) {
          row$effective_weight <- unname(effective_weights[source])
          source_rows[[i]] <- row
        }
      }
    }
    block_rows[[length(block_rows) + 1L]] <- data.frame(
      block = block, omics_type = block_type,
      requested_sources = length(requested_sources),
      retained_sources = length(retained_sources), status = "retained",
      stringsAsFactors = FALSE
    )
  }

  source_summary <- if (length(source_rows)) {
    do.call(rbind, source_rows)
  } else {
    data.frame(
      block=character(), omics_type=character(), source=character(),
      evidence_class=character(), coverage=numeric(), status=character(),
      effective_weight=numeric(), stringsAsFactors = FALSE
    )
  }
  block_summary <- if (length(block_rows)) {
    do.call(rbind, block_rows)
  } else {
    data.frame(
      block=character(), omics_type=character(), requested_sources=integer(),
      retained_sources=integer(), status=character(), stringsAsFactors = FALSE
    )
  }
  if (retained_total == 0L) {
    stop(
      "Network prior retained no usable network source. Supply matching ",
      "network_snapshots or custom_sources and a compatible feature_mapping/annotation bundle.",
      call. = FALSE
    )
  }
  neutral_blocks <- block_summary$block[block_summary$status != "retained"]
  if (length(neutral_blocks)) {
    warning(
      "Automatic network prior left block(s) neutral because no source was retained: ",
      paste(neutral_blocks, collapse = ", "), call. = FALSE
    )
  }
  result <- list(
    weights = full_weights,
    source_summary = source_summary,
    block_summary = block_summary,
    source_reports = source_reports,
    feature_mapping = resolved_feature_mapping,
    feature_mapping_summary = data.frame(
      features = length(feature_names),
      mapping_rows = nrow(resolved_feature_mapping),
      mapped_rows = sum(resolved_feature_mapping$mapping_status == "mapped"),
      unresolved_rows = sum(resolved_feature_mapping$mapping_status == "unresolved"),
      multi_target_features = sum(table(resolved_feature_mapping$feature_id) > 1L),
      annotation_bundle = if (is.null(annotation)) NA_character_ else basename(annotation$path),
      tax_id = if (is.null(annotation)) NA_character_ else if ("tax_id" %in% names(annotation$manifest)) annotation$manifest[["tax_id"]] else NA_character_,
      stringsAsFactors = FALSE
    ),
    omics_type = type_map,
    network_mode = network_mode,
    hetionet_method = if (nrow(source_summary) &&
                          any(source_summary$source == "Hetionet" &
                              source_summary$status == "retained")) {
      "disease_DWPC"
    } else {
      "not_used"
    },
    hetionet_disease_id = hetionet_disease_id,
    network_min_coverage = network_min_coverage,
    strength = strength,
    bounds = c(lower = lower, upper = upper)
  )
  if (return_report) result else full_weights
}

#' Run network mapping/source diagnostics before bootstrap fitting
#'
#' This helper uses the same mapping, source selection, coverage gating, and
#' raw-to-weight construction as the internal network-prior engine, but returns
#' the report explicitly so callers can inspect it before fitting. It does not
#' change the prior formulas.
#'
#' @param feature_names Unique model feature names.
#' @param ... Named arguments accepted by the network-prior builder, including
#'   \code{network_mode}, \code{omics_type}, \code{network_snapshots},
#'   \code{network_sources}, \code{network_source_weights},
#'   \code{feature_mapping}, \code{annotation_bundle}, \code{custom_sources},
#'   \code{network_min_coverage}, \code{strength}, and
#'   \code{source_error_action}. Use \code{network_mode = "auto"} (the
#'   default) rather than \code{network_prior} for this diagnostic helper.
#' @return A network-prior diagnostic list, including source and block
#'   summaries, feature-mapping summary, and final weights.
#' @export
network_preflight <- function(feature_names, ...) {
  dots <- list(...)
  dots$return_report <- TRUE
  do.call(build_omics_network_prior,
          c(list(feature_names = feature_names), dots))
}
