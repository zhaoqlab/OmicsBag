.omicsbag_save_pdf <- function(plot_object, path) {
  if (!is.character(path) || length(path) != 1L || is.na(path) || !nzchar(path)) {
    stop("path must be one non-empty file path", call. = FALSE)
  }
  directory <- dirname(path)
  if (!dir.exists(directory)) dir.create(directory, recursive = TRUE, showWarnings = FALSE)
  if (!dir.exists(directory)) stop("Could not create plot directory: ", directory, call. = FALSE)
  tmp <- tempfile(pattern = paste0(".", basename(path), "-"),
                  tmpdir = directory, fileext = ".pdf")
  completed <- FALSE
  on.exit({
    if (!completed && file.exists(tmp)) unlink(tmp)
  }, add = TRUE)
  grDevices::pdf(tmp)
  device_id <- grDevices::dev.cur()
  tryCatch(
    print(plot_object),
    finally = {
      open_devices <- grDevices::dev.list()
      if (!is.null(open_devices) && device_id %in% open_devices) {
        grDevices::dev.off(which = device_id)
      }
    }
  )
  backup <- NULL
  if (file.exists(path)) {
    backup <- tempfile(pattern = paste0(".", basename(path), "-backup-"),
                       tmpdir = directory, fileext = ".pdf")
    if (!file.rename(path, backup)) {
      stop("Could not stage the existing plot file for replacement: ", path,
           call. = FALSE)
    }
  }
  finalized <- file.rename(tmp, path)
  if (!finalized) {
    finalized <- file.copy(tmp, path, overwrite = FALSE)
    if (finalized) unlink(tmp)
  }
  if (!finalized) {
    if (!is.null(backup) && file.exists(backup)) {
      restored <- file.rename(backup, path)
      if (!restored) {
        warning(
          "Could not restore the previous plot after replacement failure; backup remains at: ",
          backup, call. = FALSE
        )
      }
    }
    stop("Could not finalize plot file: ", path, call. = FALSE)
  }
  if (!is.null(backup) && file.exists(backup)) unlink(backup)
  completed <- TRUE
  invisible(path)
}

.validate_omicsbag_integer <- function(value, name, minimum = 1L) {
  if (!is.numeric(value) || length(value) != 1L || !is.finite(value) ||
      value != as.integer(value) || value < minimum) {
    stop(name, " must be one integer >= ", minimum, call. = FALSE)
  }
  as.integer(value)
}

.validate_omicsbag_seed <- function(seed, name = "seed") {
  if (is.null(seed)) return(NULL)
  if (!is.numeric(seed) || length(seed) != 1L || !is.finite(seed) ||
      seed != as.integer(seed) || seed < 0 || seed > 2147483646) {
    stop(name, " must be NULL or an integer in [0, 2147483646].", call. = FALSE)
  }
  as.integer(seed)
}


.validate_omicsbag_sample_names <- function(sample_names, label = "sample names") {
  if (is.null(sample_names) || !is.character(sample_names) || !length(sample_names) ||
      anyNA(sample_names) || any(!nzchar(sample_names)) || anyDuplicated(sample_names)) {
    stop(label, " must be unique, non-empty, and non-missing for name-based alignment.",
         call. = FALSE)
  }
  sample_names
}

.prepare_omicsbag_features <- function(x) {
  x <- as.matrix(x)
  if (length(dim(x)) != 2L || nrow(x) < 3L || ncol(x) < 2L) {
    stop(
      "Input assay must contain at least three samples and two features",
      call. = FALSE
    )
  }
  if (!is.numeric(x)) {
    stop(
      "Input assay must be numeric; implicit character/factor coercion is not supported",
      call. = FALSE
    )
  }
  storage.mode(x) <- "double"
  if (anyNA(x) || any(!is.finite(x))) {
    stop(
      "Input assay must be numeric and finite; impute or remove missing values before OmicsBag",
      call. = FALSE
    )
  }
  feature_names <- colnames(x)
  if (is.null(feature_names)) {
    feature_names <- paste0("X_", seq_len(ncol(x)))
    colnames(x) <- feature_names
  }
  if (anyNA(feature_names) || any(feature_names == "") ||
      anyDuplicated(feature_names)) {
    stop("Input feature names must be unique and non-empty", call. = FALSE)
  }
  x
}

.prepare_omicsbag_covariates <- function(covariates, sample_names, n,
                                        feature_names = NULL) {
  if (is.null(covariates)) return(NULL)
  # A data.frame stores automatically generated row names in compact integer
  # form (c(NA, -n)). Preserve that metadata before row.names() materializes
  # them as "1", "2", ...; explicit numeric-looking patient IDs must still
  # be aligned by sample name.
  covariate_row_metadata <- if (is.data.frame(covariates)) {
    attr(covariates, "row.names")
  } else if (!is.null(dim(covariates))) {
    rownames(covariates)
  } else {
    NULL
  }
  automatic_row_names <- is.null(covariate_row_metadata) ||
    (is.integer(covariate_row_metadata) &&
       identical(covariate_row_metadata, seq_len(n))) ||
    (length(covariate_row_metadata) == 2L &&
       is.na(covariate_row_metadata[[1L]]) &&
       identical(as.integer(covariate_row_metadata[[2L]]), -as.integer(n)))

  if (is.atomic(covariates) && is.null(dim(covariates))) {
    covariates <- data.frame(covariate = covariates, check.names = FALSE)
  } else {
    covariates <- as.data.frame(covariates, check.names = FALSE)
  }
  if (nrow(covariates) != n || ncol(covariates) < 1L) {
    stop(
      "covariates must have one row per sample and at least one column",
      call. = FALSE
    )
  }
  if (is.null(names(covariates)) || anyNA(names(covariates)) ||
      any(!nzchar(names(covariates))) || anyDuplicated(names(covariates))) {
    stop("covariates must have unique, non-empty column names.", call. = FALSE)
  }
  reserved_names <- c(".omicsbag_outcome", ".omicsbag_time",
                      ".omicsbag_status")
  if (any(names(covariates) %in% reserved_names)) {
    stop(
      "covariates uses reserved internal column name(s): ",
      paste(intersect(names(covariates), reserved_names), collapse = ", "),
      call. = FALSE
    )
  }

  covariate_rows <- rownames(covariates)
  if (!is.null(sample_names) && !automatic_row_names) {
    sample_names <- .validate_omicsbag_sample_names(
      sample_names, "input sample names"
    )
    if (anyNA(covariate_rows) || any(!nzchar(covariate_rows)) ||
        anyDuplicated(covariate_rows) || !setequal(sample_names, covariate_rows)) {
      missing_samples <- setdiff(sample_names, covariate_rows)
      extra_rows <- setdiff(covariate_rows, sample_names)
      stop(
        "Named covariate rows must uniquely match input samples; missing IDs: ",
        if (length(missing_samples)) paste(missing_samples, collapse = ", ") else "none",
        "; extra IDs: ",
        if (length(extra_rows)) paste(extra_rows, collapse = ", ") else "none",
        call. = FALSE
      )
    }
    covariates <- covariates[sample_names, , drop = FALSE]
  }

  design <- tryCatch(
    stats::model.matrix(~ ., data = covariates, na.action = stats::na.pass),
    error = function(error) {
      stop(
        "covariates could not be encoded: ",
        conditionMessage(error), call. = FALSE
      )
    }
  )
  design <- design[, colnames(design) != "(Intercept)", drop = FALSE]
  if (!ncol(design)) {
    stop("covariates produced no usable adjustment columns", call. = FALSE)
  }
  storage.mode(design) <- "double"
  if (anyNA(design) || any(!is.finite(design))) {
    stop(
      "covariates contains missing or non-finite values after encoding",
      call. = FALSE
    )
  }
  varying <- apply(design, 2L, function(column) length(unique(column)) > 1L)
  if (any(!varying)) {
    warning(
      "Dropping constant covariates columns: ",
      paste(colnames(design)[!varying], collapse = ", "), call. = FALSE
    )
    design <- design[, varying, drop = FALSE]
  }
  if (!ncol(design)) {
    stop("covariates contains only constant columns", call. = FALSE)
  }
  encoded_names <- make.unique(paste0(".cov_", colnames(design)), sep = "_")
  conflicting_names <- unique(c(
    encoded_names[encoded_names %in% reserved_names],
    if (is.null(feature_names)) character() else
      encoded_names[encoded_names %in% feature_names]
  ))
  if (length(conflicting_names)) {
    stop(
      "covariates columns conflict with feature names after encoding: ",
      paste(conflicting_names, collapse = ", "),
      call. = FALSE
    )
  }
  colnames(design) <- encoded_names
  rownames(design) <- sample_names
  design
}

.omicsbag_derive_seed <- function(seed, ...) {
  seed <- .validate_omicsbag_seed(seed)
  if (is.null(seed)) return(NULL)
  values <- unlist(list(seed, ...), use.names = FALSE)
  values <- suppressWarnings(as.double(values))
  if (any(!is.finite(values))) stop("seed components must be finite.", call. = FALSE)
  modulus <- 2147483646
  # An order-sensitive rolling hash keeps bootstrap/permutation/feature
  # components distinct while avoiding integer overflow in long runs. Encode
  # the sign explicitly so negative and positive components cannot collide.
  value <- 0
  for (component in values) {
    encoded <- (2 * (abs(component) %% modulus) +
                  as.double(component < 0)) %% modulus
    value <- (value * 1000003 + encoded) %% modulus
  }
  value <- value + 1
  as.integer(value)
}

.append_omicsbag_covariates <- function(x, penalty_factor, covariates) {
  x <- as.matrix(x)
  if (is.null(covariates)) {
    return(list(x = x, penalty_factor = penalty_factor))
  }
  if (!is.numeric(x) || any(!is.finite(x)) || is.null(colnames(x)) ||
      anyNA(colnames(x)) || any(!nzchar(colnames(x))) ||
      anyDuplicated(colnames(x))) {
    stop("x must be a finite numeric matrix with unique feature names.",
         call. = FALSE)
  }
  feature_penalty <- if (is.null(penalty_factor)) {
    rep(1, ncol(x))
  } else {
    if (!is.numeric(penalty_factor) || length(penalty_factor) != ncol(x) ||
        any(!is.finite(penalty_factor)) || any(penalty_factor < 0)) {
      stop("penalty_factor must be finite, non-negative, and match ncol(x).",
           call. = FALSE)
    }
    if (!is.null(names(penalty_factor))) {
      if (anyNA(names(penalty_factor)) || any(!nzchar(names(penalty_factor))) ||
          anyDuplicated(names(penalty_factor)) ||
          !setequal(names(penalty_factor), colnames(x))) {
        stop("Named penalty_factor must uniquely cover the feature names.",
             call. = FALSE)
      }
      penalty_factor <- penalty_factor[colnames(x)]
    }
    as.numeric(penalty_factor)
  }
  names(feature_penalty) <- colnames(x)
  covariates <- as.matrix(covariates)
  if (!is.numeric(covariates) || nrow(covariates) != nrow(x) ||
      any(!is.finite(covariates)) || is.null(colnames(covariates)) ||
      anyNA(colnames(covariates)) || any(!nzchar(colnames(covariates))) ||
      anyDuplicated(colnames(covariates)) ||
      any(colnames(covariates) %in% colnames(x))) {
    stop("covariates must be finite numeric, row-compatible, and have unique names distinct from features.",
         call. = FALSE)
  }
  covariate_penalty <- rep(0, ncol(covariates))
  names(covariate_penalty) <- colnames(covariates)
  list(
    x = cbind(x, covariates),
    penalty_factor = c(feature_penalty, covariate_penalty)
  )
}
