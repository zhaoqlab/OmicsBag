# Reproducibility and preflight helpers.  These are deliberately separate from
# the model-fitting code: they report interface and data problems without
# changing the statistical procedure used by OmicsBag.

.omicsbag_object_fingerprint <- function(x) {
  if (is.null(x)) return(NA_character_)
  path <- tempfile("omicsbag-fingerprint-", fileext = ".bin")
  on.exit(unlink(path), add = TRUE)
  writeBin(serialize(x, connection = NULL, version = 2L), path)
  unname(tools::md5sum(path))
}

.omicsbag_package_versions <- function() {
  packages <- c(
    "OmicsBag", "glmnet", "ggplot2", "SummarizedExperiment", "survival",
    "jsonlite", "OmicsBagNetworkData"
  )
  stats::setNames(vapply(packages, function(package) {
    tryCatch(as.character(utils::packageVersion(package)),
             error = function(e) NA_character_)
  }, character(1)), packages)
}

#' Report the OmicsBag analysis environment
#'
#' Returns versions that are relevant to reproducibility.  The source hash is
#' populated for development installations that carry a RemoteSha, GithubSHA1,
#' or the OMICSBAG_SOURCE_HASH environment variable; CRAN binaries normally do
#' not carry a source-control hash and return NA.
#'
#' @return A named list suitable for saving with an analysis result.
#' @export
omicsbag_session_info <- function() {
  description <- tryCatch(utils::packageDescription("OmicsBag"),
                          error = function(e) list())
  source_hash <- Sys.getenv("OMICSBAG_SOURCE_HASH", unset = "")
  if (!nzchar(source_hash)) {
    source_hash <- description$RemoteSha
    if (is.null(source_hash) || !nzchar(source_hash)) source_hash <- description$GithubSHA1
    if (is.null(source_hash) || !nzchar(source_hash)) source_hash <- NA_character_
  }
  bioc_version <- if (requireNamespace("BiocVersion", quietly = TRUE)) {
    as.character(utils::packageVersion("BiocVersion"))
  } else {
    NA_character_
  }
  list(
    R_version = as.character(getRversion()),
    platform = R.version$platform,
    Bioconductor_version = bioc_version,
    OmicsBag_version = as.character(utils::packageVersion("OmicsBag")),
    package_versions = .omicsbag_package_versions(),
    source_hash = source_hash
  )
}

#' Check an OmicsBag analysis before fitting
#'
#' Performs non-fitting validation of package availability, a
#' SummarizedExperiment input, outcome encoding, bootstrap indices and an
#' optional sample-level CV fold assignment.  It returns all detected problems
#' together. Bootstrap index lengths assume full-size resampling. Cox time
#' and status use the same outcome encoding as the model fit. Network-resource diagnostics
#' remain available from \code{network_preflight()}.
#'
#' @param data A SummarizedExperiment with features in rows and samples in
#'   columns.
#' @param outcome Outcome column name(s) in \code{colData(data)}.
#' @param family Outcome family accepted by \code{OmicsBag()}.
#' @param learner Learner specification passed to \code{OmicsBag()}.
#' @param bootstrap_replicates Number of bootstrap replicates.
#' @param bootstrap_indices Optional list of bootstrap sample-index vectors.
#' @param foldid Optional integer CV-fold label for every original sample.
#' @param nfolds Requested CV fold count when \code{foldid} is absent.
#' @param selection_method Selection method accepted by \code{OmicsBag()}.
#' @param cox_event Original status label denoting an observed Cox event (default 1).
#' @return A list with \code{ok}, \code{errors}, \code{warnings}, and session
#'   metadata.  An empty error vector indicates that these checks passed.
#' @export
omicsbag_preflight <- function(
    data, outcome,
    family = c("gaussian", "binomial", "poisson", "multinomial", "cox", "mgaussian"),
    learner = "glmnet", bootstrap_replicates = 1000L,
    bootstrap_indices = NULL, foldid = NULL, nfolds = 4L,
    selection_method = c("CEP", "PST", "PERT"), cox_event = 1) {
  errors <- character()
  warnings <- character()
  add_error <- function(expr) {
    result <- tryCatch({ force(expr); NULL }, error = function(e) conditionMessage(e))
    if (!is.null(result)) errors <<- c(errors, result)
  }
  family <- tryCatch(match.arg(family), error = function(e) {
    errors <<- c(errors, conditionMessage(e)); NA_character_
  })
  selection_method <- tryCatch(match.arg(selection_method), error = function(e) {
    errors <<- c(errors, conditionMessage(e)); NA_character_
  })
  required <- c("glmnet", "SummarizedExperiment", "survival")
  missing_packages <- required[!vapply(required, requireNamespace, logical(1), quietly = TRUE)]
  if (length(missing_packages)) {
    errors <- c(errors, paste0("Required package(s) not installed: ",
                               paste(missing_packages, collapse = ", "), "."))
  }
  if (!inherits(data, "SummarizedExperiment")) {
    errors <- c(errors, "data must inherit from SummarizedExperiment.")
  } else {
    assay <- tryCatch(SummarizedExperiment::assay(data), error = function(e) e)
    if (inherits(assay, "error") || !is.numeric(assay) || any(!is.finite(assay))) {
      errors <- c(errors, "SummarizedExperiment assay must contain only finite numeric values.")
    }
    if (is.null(rownames(data)) || anyNA(rownames(data)) || any(!nzchar(rownames(data))) ||
        anyDuplicated(rownames(data))) {
      errors <- c(errors, "Feature names must be non-missing and unique.")
    }
    if (is.null(colnames(data)) || anyNA(colnames(data)) || any(!nzchar(colnames(data))) ||
        anyDuplicated(colnames(data))) {
      errors <- c(errors, "Sample names must be non-missing and unique.")
    }
    if (!is.character(outcome) || !length(outcome) || anyNA(outcome) ||
        any(!nzchar(outcome)) || anyDuplicated(outcome) ||
        any(!outcome %in% colnames(SummarizedExperiment::colData(data)))) {
      errors <- c(errors, "outcome must name unique column(s) in colData(data).")
    }
    n <- ncol(data)
    add_error(.validate_omicsbag_integer(bootstrap_replicates, "bootstrap_replicates"))
    add_error(.validate_omicsbag_integer(nfolds, "nfolds", minimum = 3L))
    add_error(.validate_omicsbag_foldid(foldid, n = n, nfolds = nfolds))
    if (!is.null(bootstrap_indices)) {
      if (!is.list(bootstrap_indices) || length(bootstrap_indices) != bootstrap_replicates) {
        errors <- c(errors, "bootstrap_indices must be a list with bootstrap_replicates elements.")
      } else if (any(!vapply(bootstrap_indices, function(index) {
        is.numeric(index) && length(index) == n && all(is.finite(index)) &&
          all(index == as.integer(index)) && all(index >= 1L & index <= n)
      }, logical(1)))) {
        errors <- c(errors, "Each bootstrap index vector must contain one valid sample index per sample.")
      }
    }
    if (identical(family, "cox") && is.character(outcome) && length(outcome) &&
        all(outcome %in% colnames(SummarizedExperiment::colData(data)))) {
      add_error(.prepare_omicsbag_outcome(
        SummarizedExperiment::colData(data)[, outcome, drop = FALSE],
        family, cox_event = cox_event
      ))
    } else if (!is.na(family) && family != "cox" && !identical(cox_event, 1)) {
      errors <- c(errors, "cox_event is available only when family='cox'.")
    }
  }
  if (identical(learner, "glmnet") && !requireNamespace("glmnet", quietly = TRUE)) {
    errors <- c(errors, "The default glmnet learner requires the glmnet package.")
  }
  learner_info <- tryCatch(.resolve_omicsbag_learner(learner),
                           error = function(e) e)
  if (inherits(learner_info, "error")) {
    errors <- c(errors, conditionMessage(learner_info))
  } else {
    control <- tryCatch(.merge_omicsbag_learner_control(learner_info),
                        error = function(e) e)
    if (inherits(control, "error")) {
      errors <- c(errors, conditionMessage(control))
    } else if (identical(learner_info$id, "glmnet")) {
      # This validates alpha, lambda_type and stability top-k without fitting.
      checked <- tryCatch(.validate_omicsbag_glmnet_control(control),
                          error = function(e) e)
      if (inherits(checked, "error")) errors <- c(errors, conditionMessage(checked))
    }
  }
  list(
    ok = !length(errors), errors = unique(errors), warnings = unique(warnings),
    family = family, selection_method = selection_method,
    session = omicsbag_session_info()
  )
}
