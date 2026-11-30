# Omics-block utilities for OmicsBag

# ============================================================================
# Stabilized size prior
# ============================================================================

# Internal helper: validate and align feature-to-omics assignments.
.omicsbag_prepare_omics_groups <- function(omics_groups, feature_names = NULL) {
  if (!is.character(omics_groups) && !is.factor(omics_groups)) {
    stop("omics_groups must be a character or factor vector.", call. = FALSE)
  }
  groups <- as.character(omics_groups)
  if (!length(groups) || anyNA(groups) || any(!nzchar(groups))) {
    stop("omics_groups must contain non-empty, non-missing group labels.",
         call. = FALSE)
  }

  if (!is.null(feature_names)) {
    if (!is.character(feature_names) || !length(feature_names) ||
        anyNA(feature_names) || any(!nzchar(feature_names)) ||
        anyDuplicated(feature_names)) {
      stop("feature_names must contain unique, non-empty names.", call. = FALSE)
    }
    if (!is.null(names(omics_groups))) {
      nms <- names(omics_groups)
      if (anyNA(nms) || any(!nzchar(nms)) || anyDuplicated(nms) ||
          !setequal(nms, feature_names)) {
        stop(
          "Named omics_groups must uniquely cover exactly the feature names.",
          call. = FALSE
        )
      }
      groups <- groups[match(feature_names, nms)]
      names(groups) <- feature_names
    } else {
      if (length(groups) != length(feature_names)) {
        stop(
          "Length of omics_groups must equal the number of candidate features.",
          call. = FALSE
        )
      }
      names(groups) <- feature_names
    }
  }
  groups
}

# Internal helper: validate stabilized-correction strength.
.omicsbag_validate_size_gamma <- function(size_gamma) {
  if (!is.numeric(size_gamma) || length(size_gamma) != 1L ||
      !is.finite(size_gamma) || size_gamma < 0 || size_gamma > 1) {
    stop("size_gamma must be one finite number in [0, 1].", call. = FALSE)
  }
  as.numeric(size_gamma)
}


# Internal helper: resolve the single public omics-block weighting interface.
#
# The mode is explicit and mutually exclusive:
#   none        -> no omics-block weighting
#   stabilized  -> built-in eligible-size correction, controlled by size_gamma
#   custom      -> user-supplied omics_weights
#
# size_gamma is intentionally meaningful only for stabilized mode; explicitly
# supplying it in another mode is rejected rather than silently ignored.
.omicsbag_resolve_size_prior <- function(
    size_prior, size_gamma = 0.25, size_gamma_supplied = FALSE,
    omics_weights = NULL) {
  mode <- match.arg(size_prior, c("none", "stabilized", "custom"))

  if (!is.logical(size_gamma_supplied) || length(size_gamma_supplied) != 1L ||
      is.na(size_gamma_supplied)) {
    stop("size_gamma_supplied must be TRUE or FALSE.", call. = FALSE)
  }

  if (mode == "stabilized") {
    gamma <- .omicsbag_validate_size_gamma(size_gamma)
    if (!is.null(omics_weights)) {
      stop("omics_weights must be NULL when size_prior='stabilized'.",
           call. = FALSE)
    }
  } else {
    if (isTRUE(size_gamma_supplied)) {
      stop("size_gamma is used only when size_prior='stabilized'.",
           call. = FALSE)
    }
    gamma <- NULL

    if (mode == "custom") {
      if (is.null(omics_weights)) {
        stop("size_prior='custom' requires omics_weights.", call. = FALSE)
      }
    } else if (!is.null(omics_weights)) {
      stop("omics_weights is used only when size_prior='custom'.",
           call. = FALSE)
    }
  }

  list(mode = mode, gamma = gamma)
}

# Internal helper: stabilized inverse-square-root block-size correction.
#
# Let p_g be the number of eligible candidate features in omics block g:
#   r_g = p_g^(-1/2) / mean_h[p_h^(-1/2)]
#   w_g = 1 + gamma * (r_g - 1)
#
# size_gamma = 0 gives equal weights; size_gamma = 1 is the full
# inverse-square-root boundary. Only the stabilized formulation is exposed
# through OmicsBag(size_prior = "stabilized").
.omicsbag_size_prior_block_weights <- function(omics_groups, size_gamma = 0.25) {
  groups <- .omicsbag_prepare_omics_groups(omics_groups)
  size_gamma <- .omicsbag_validate_size_gamma(size_gamma)

  counts <- table(groups)
  dimensions <- stats::setNames(as.numeric(counts), names(counts))
  reference <- dimensions^(-0.5)
  reference <- reference / mean(reference)
  weights <- 1 + size_gamma * (reference - 1)

  # Preserve the exact mean-one block-weight invariant up to floating point.
  weights <- weights / mean(weights)
  stats::setNames(as.numeric(weights), names(dimensions))
}

# Internal helper: expand block weights to feature-level prior weights.
.omicsbag_size_prior_feature_weights <- function(
    feature_names, omics_groups, size_gamma = 0.25) {
  groups <- .omicsbag_prepare_omics_groups(
    omics_groups = omics_groups,
    feature_names = feature_names
  )
  block_weights <- .omicsbag_size_prior_block_weights(
    groups, size_gamma = size_gamma
  )
  feature_weights <- block_weights[groups]
  names(feature_weights) <- feature_names
  list(
    block_weights = block_weights,
    feature_weights = stats::setNames(as.numeric(feature_weights), feature_names),
    group_sizes = table(groups)
  )
}

# Internal helper: validate user-supplied omics-block weights and expand them
# to feature-level prior weights. Custom block weights are normalized to
# unweighted block mean one so their scale is comparable to the stabilized
# size prior; their relative ratios are preserved exactly before final bounds.
.omicsbag_custom_omics_feature_weights <- function(
    feature_names, omics_groups, omics_weights) {
  groups <- .omicsbag_prepare_omics_groups(
    omics_groups = omics_groups,
    feature_names = feature_names
  )
  block_names <- unique(groups)

  if (!is.numeric(omics_weights) || !length(omics_weights) ||
      any(!is.finite(omics_weights)) || any(omics_weights <= 0)) {
    stop("omics_weights must be a named numeric vector of finite strictly positive values.",
         call. = FALSE)
  }
  if (is.null(names(omics_weights)) || anyNA(names(omics_weights)) ||
      any(!nzchar(names(omics_weights))) || anyDuplicated(names(omics_weights))) {
    stop("omics_weights must have unique, non-empty omics-group names.",
         call. = FALSE)
  }
  missing_groups <- setdiff(block_names, names(omics_weights))
  extra_groups <- setdiff(names(omics_weights), block_names)
  if (length(missing_groups)) {
    stop("omics_weights is missing weights for omics groups: ",
         paste(missing_groups, collapse = ", "), call. = FALSE)
  }
  if (length(extra_groups)) {
    stop("omics_weights contains groups not present in omics_groups: ",
         paste(extra_groups, collapse = ", "), call. = FALSE)
  }

  supplied <- stats::setNames(
    as.numeric(omics_weights[block_names]), block_names
  )
  normalized <- supplied / mean(supplied)
  feature_weights <- normalized[groups]
  names(feature_weights) <- feature_names

  list(
    supplied_block_weights = supplied,
    block_weights = normalized,
    feature_weights = stats::setNames(as.numeric(feature_weights), feature_names),
    group_sizes = table(groups)
  )
}


#' Integrate patient-by-feature omics matrices
#'
#' Aligns a named list of patient-by-feature matrices by sample identifier,
#' prefixes every feature with its user-defined omics block name, and returns
#' the integrated matrix together with an aligned \code{omics_groups} vector
#' and feature mapping table. Block names are not restricted to any fixed set:
#' \code{RNA}, \code{PROT}, \code{METH}, and \code{METAB} are conventional
#' examples only.
#'
#' @param assays Named list of numeric matrices or data.frames, each arranged
#'   as patients (rows) by features (columns).
#' @param sample_policy \code{"intersect"} retains samples present in every
#'   assay; \code{"error"} requires identical sample sets.
#' @param prefix_sep Separator between the user-defined omics name and original
#'   feature identifier.
#' @return A list with \code{matrix}, \code{omics_groups}, \code{feature_map},
#'   \code{feature_mapping}, and \code{sample_ids}. \code{feature_mapping}
#'   follows the common OmicsBag mapping contract (feature_id, omics_type,
#'   target_id, target_id_type) and can be passed directly to
#'   \code{OmicsBag(feature_mapping=...)}. The returned matrix is patients by
#'   prefixed unique features. To place it in an OmicsBag
#'   \code{SummarizedExperiment}, transpose it because OmicsBag assays use
#'   features in rows and samples in columns.
#' @examples
#' rna <- matrix(rnorm(12), 3, 4,
#'   dimnames = list(paste0("P", 1:3), c("TP53", "KRAS", "APC", "MYC")))
#' prot <- matrix(rnorm(6), 3, 2,
#'   dimnames = list(paste0("P", 1:3), c("TP53", "EGFR")))
#' integrated <- integrate_omics_data(list(RNA = rna, PROT = prot))
#' integrated$omics_groups
#' @export
integrate_omics_data <- function(
    assays,
    sample_policy = c("intersect", "error"),
    prefix_sep = "::") {
  sample_policy <- match.arg(sample_policy)
  if (!is.list(assays) || !length(assays) || is.null(names(assays)) ||
      anyNA(names(assays)) || any(names(assays) == "") || anyDuplicated(names(assays))) {
    stop("assays must be a named non-empty list with unique, non-empty omics names.")
  }
  if (!is.character(prefix_sep) || length(prefix_sep) != 1L ||
      is.na(prefix_sep) || !nzchar(prefix_sep)) {
    stop("prefix_sep must be one non-empty string.")
  }
  if (any(grepl(prefix_sep, names(assays), fixed = TRUE))) {
    stop(
      "Omics block names must not contain prefix_sep; use a different block ",
      "name or separator so prefixed feature IDs remain unambiguous.",
      call. = FALSE
    )
  }
  validate_assay <- function(x, name) {
    x <- as.matrix(x)
    if (!is.numeric(x) || !nrow(x) || !ncol(x) || any(!is.finite(x))) {
      stop("Assay '", name, "' must be a non-empty finite numeric matrix.")
    }
    if (is.null(rownames(x)) || anyNA(rownames(x)) || any(rownames(x) == "") ||
        anyDuplicated(rownames(x))) {
      stop("Assay '", name, "' must have unique, non-empty sample row names.")
    }
    if (is.null(colnames(x)) || anyNA(colnames(x)) || any(colnames(x) == "") ||
        anyDuplicated(colnames(x))) {
      stop("Assay '", name, "' must have unique, non-empty feature column names.")
    }
    if (any(grepl(prefix_sep, colnames(x), fixed = TRUE))) {
      stop(
        "Assay '", name, "' contains feature IDs with prefix_sep ('",
        prefix_sep, "'). Choose a different separator or sanitize feature IDs ",
        "so integrated feature names remain unambiguous.", call. = FALSE
      )
    }
    x
  }
  assays <- Map(validate_assay, assays, names(assays))

  sample_sets <- lapply(assays, rownames)
  first_samples <- sample_sets[[1]]
  if (sample_policy == "error") {
    if (!all(vapply(sample_sets, function(x) setequal(x, first_samples), logical(1)))) {
      stop("All assays must have identical sample IDs when sample_policy='error'.")
    }
    sample_ids <- first_samples
  } else {
    sample_ids <- Reduce(intersect, sample_sets)
    sample_ids <- first_samples[first_samples %in% sample_ids]
    if (!length(sample_ids)) stop("No samples are shared across all assays.")
  }
  sample_report <- data.frame(
    assay = names(assays), input_samples = vapply(sample_sets, length, integer(1)),
    retained_samples = vapply(sample_sets, function(x) sum(x %in% sample_ids), integer(1)),
    dropped_samples = vapply(sample_sets, function(x) sum(!x %in% sample_ids), integer(1)),
    stringsAsFactors = FALSE
  )
  if (sample_policy == "intersect" && any(sample_report$dropped_samples > 0L)) {
    warning("sample_policy='intersect' removed non-shared samples; inspect sample_report.", call. = FALSE)
  }
  prefixed <- Map(function(x, block) {
    x <- x[sample_ids, , drop = FALSE]
    colnames(x) <- paste0(block, prefix_sep, colnames(x))
    x
  }, assays, names(assays))
  integrated <- do.call(cbind, prefixed)
  if (anyDuplicated(colnames(integrated))) {
    stop("Prefixed feature names are not unique; change omics names or prefix_sep.")
  }
  original_ids <- unlist(lapply(assays, colnames), use.names = FALSE)
  block <- rep(names(assays), vapply(assays, ncol, integer(1)))
  feature_map <- data.frame(
    feature = colnames(integrated), omics = block, original_id = original_ids,
    stringsAsFactors = FALSE
  )
  omics_groups <- stats::setNames(feature_map$omics, feature_map$feature)
  feature_mapping <- data.frame(
    feature_id = feature_map$feature,
    omics_type = feature_map$omics,
    target_id = feature_map$original_id,
    target_id_type = "auto",
    stringsAsFactors = FALSE
  )
  list(matrix = integrated, omics_groups = omics_groups,
       feature_map = feature_map, feature_mapping = feature_mapping,
       sample_ids = sample_ids, sample_policy = sample_policy,
       sample_report = sample_report, prefix_sep = prefix_sep)
}

