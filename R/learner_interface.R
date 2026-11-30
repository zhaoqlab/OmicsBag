# Lightweight learner adapter for OmicsBag.
#
# The contract intentionally keeps the model-engine boundary small without
# depending on a full external machine-learning framework. OmicsBag requires
# fitting, prediction, and selected-feature extraction. Feature importance,
# biological-prior support, OOB scoring, and internal CV are declared as
# explicit learner capabilities.

.OMICSBAG_MIN_GLMNET_VERSION <- "4.1.0"

.require_omicsbag_glmnet <- function() {
  if (!requireNamespace("glmnet", quietly = TRUE)) {
    stop("The reference learner requires package 'glmnet'.", call. = FALSE)
  }
  installed <- utils::packageVersion("glmnet")
  required <- package_version(.OMICSBAG_MIN_GLMNET_VERSION)
  if (installed < required) {
    stop(
      "The reference learner requires glmnet >= ",
      .OMICSBAG_MIN_GLMNET_VERSION,
      "; installed version is ", as.character(installed), ".",
      call. = FALSE
    )
  }
  invisible(installed)
}

.fit_cv_glmnet <- function(x, y, family, cox.ties = NULL, ...) {
  .require_omicsbag_glmnet()
  if (!is.matrix(x) || ncol(x) < 1L) {
    stop("The reference glmnet learner requires at least one design column.",
         call. = FALSE)
  }
  if (identical(family, "cox") && !inherits(y, "Surv")) {
    y_matrix <- if (is.data.frame(y)) as.matrix(y) else y
    if (!is.matrix(y_matrix) || ncol(y_matrix) != 2L) {
      stop("Cox glmnet fitting requires a Surv object or a two-column time/status outcome.",
           call. = FALSE)
    }
    y <- survival::Surv(
      as.numeric(y_matrix[, 1L]), as.numeric(y_matrix[, 2L])
    )
  }
  args <- c(list(x = x, y = y, family = family), list(...))
  if (identical(family, "cox")) {
    if (is.null(cox.ties)) cox.ties <- "efron"
    cox.ties <- match.arg(cox.ties, c("efron", "breslow"))
    if ("cox.ties" %in% names(formals(glmnet::glmnet))) {
      args$cox.ties <- cox.ties
    } else {
      args$cox.ties <- NULL
      if (!identical(cox.ties, "breslow") &&
          !isTRUE(.omicsbag_runtime_state$cox_ties_unsupported_warned)) {
        warning(
          "Installed glmnet does not expose cox.ties; requested '",
          cox.ties, "' was not forwarded and glmnet's default tie handling is used.",
          call. = FALSE
        )
        .omicsbag_runtime_state$cox_ties_unsupported_warned <- TRUE
      }
    }
  }
  do.call(glmnet::cv.glmnet, args)
}

# Package-private state used only to suppress a repeated compatibility warning.
# Keeping it here avoids mutating the user's global options.
.omicsbag_runtime_state <- new.env(parent = emptyenv())

# Normalize learner multinomial probabilities to a sample-by-class matrix.
# Singleton third dimensions and one-object-per-class list outputs are accepted.
.omicsbag_multinomial_prediction_matrix <- function(pred) {
  if (is.list(pred)) {
    # Some learner engines return one object per class. Preserve explicit list
    # names as class labels when component matrices do not already carry them.
    list_names <- names(pred)
    pieces <- lapply(pred, function(x) {
      x_dim <- dim(x)
      if (length(x_dim) == 3L && x_dim[3L] == 1L) {
        x <- x[, , 1L, drop = FALSE]
        dim(x) <- x_dim[1:2]
      } else {
        x <- as.matrix(x)
      }
      if (ncol(x) != 1L) return(NULL)
      x
    })
    if (any(vapply(pieces, is.null, logical(1)))) return(NULL)
    pred <- do.call(cbind, pieces)
    if (is.null(colnames(pred)) && !is.null(list_names) &&
        length(list_names) == ncol(pred) && !anyNA(list_names) &&
        all(nzchar(list_names)) && !anyDuplicated(list_names)) {
      colnames(pred) <- list_names
    }
  }
  pred_dim <- dim(pred)
  if (length(pred_dim) == 3L && pred_dim[3L] == 1L) {
    pred <- pred[, , 1L, drop = FALSE]
    dim(pred) <- pred_dim[1:2]
  } else {
    pred <- as.matrix(pred)
  }
  if (!is.numeric(pred) || !nrow(pred) || !ncol(pred) ||
      any(!is.finite(pred))) return(NULL)
  tryCatch(
    .clamp_probability_matrix(pred, name = "Multinomial learner predictions"),
    error = function(e) NULL
  )
}


.validate_omicsbag_learner_capabilities <- function(capabilities,
                                                     has_importance = FALSE) {
  if (!is.list(capabilities) || is.null(names(capabilities)) ||
      anyNA(names(capabilities)) || any(!nzchar(names(capabilities))) ||
      anyDuplicated(names(capabilities))) {
    stop("capabilities must be a uniquely named list.", call. = FALSE)
  }
  allowed <- c(
    "families", "feature_prior", "feature_prior_type",
    "unpenalized_covariates", "feature_importance", "oob_performance",
    "internal_cv", "min_features"
  )
  unknown <- setdiff(names(capabilities), allowed)
  if (length(unknown)) {
    stop("Unknown learner capability field(s): ",
         paste(unknown, collapse = ", "), call. = FALSE)
  }
  families <- capabilities$families
  supported_families <- c(
    "gaussian", "binomial", "poisson", "multinomial", "cox", "mgaussian"
  )
  if (!is.character(families) || !length(families) || anyNA(families) ||
      any(!nzchar(families)) || anyDuplicated(families) ||
      !all(families %in% supported_families)) {
    stop(
      "capabilities$families must be a unique non-empty subset of: ",
      paste(supported_families, collapse = ", "), call. = FALSE
    )
  }
  flag_names <- setdiff(allowed, c("families", "min_features", "feature_prior_type"))
  output <- list(families = families)
  for (name in flag_names) {
    value <- capabilities[[name]]
    if (is.null(value)) {
      value <- identical(name, "feature_importance") && isTRUE(has_importance)
    }
    if (!is.logical(value) || length(value) != 1L || is.na(value)) {
      stop("capabilities$", name, " must be TRUE or FALSE.", call. = FALSE)
    }
    output[[name]] <- value
  }
  min_features <- capabilities$min_features
  if (is.null(min_features)) min_features <- 1L
  if (!is.numeric(min_features) || length(min_features) != 1L ||
      !is.finite(min_features) || min_features < 1 ||
      min_features != as.integer(min_features)) {
    stop("capabilities$min_features must be one positive integer.", call. = FALSE)
  }
  output$min_features <- as.integer(min_features)
  prior_type <- capabilities$feature_prior_type
  if (is.null(prior_type)) {
    prior_type <- if (isTRUE(output$feature_prior)) "penalty" else "none"
  }
  if (!is.character(prior_type) || length(prior_type) != 1L ||
      is.na(prior_type) || !prior_type %in%
      c("none", "penalty", "feature_sampling", "split_sampling",
        "feature_scaling", "custom")) {
    stop(
      "capabilities$feature_prior_type must be one of: none, penalty, ",
      "feature_sampling, split_sampling, feature_scaling, custom.",
      call. = FALSE
    )
  }
  if (isTRUE(output$feature_prior) && identical(prior_type, "none")) {
    stop("feature_prior=TRUE requires feature_prior_type != 'none'.", call. = FALSE)
  }
  if (!isTRUE(output$feature_prior) && !identical(prior_type, "none")) {
    stop("feature_prior=FALSE requires feature_prior_type='none'.", call. = FALSE)
  }
  output$feature_prior_type <- prior_type
  if (isTRUE(output$unpenalized_covariates) && !isTRUE(output$feature_prior)) {
    stop(
      "unpenalized_covariates capability requires feature_prior=TRUE because ",
      "OmicsBag represents adjustment covariates with zero penalty factors.",
      call. = FALSE
    )
  }
  if (isTRUE(output$feature_importance) && !isTRUE(has_importance)) {
    stop(
      "feature_importance capability is TRUE but no feature_importance extractor was supplied.",
      call. = FALSE
    )
  }
  output
}

.validate_omicsbag_learner_method <- function(fun, method, required) {
  if (!is.function(fun)) {
    stop("Learner method '", method, "' must be a function.", call. = FALSE)
  }
  formal_names <- names(formals(fun))
  if (!"..." %in% formal_names) {
    missing <- setdiff(required, formal_names)
    if (length(missing)) {
      stop(
        "Learner method '", method, "' must accept argument(s): ",
        paste(missing, collapse = ", "),
        ", or include ... .", call. = FALSE
      )
    }
  }
  invisible(TRUE)
}

#' Construct an OmicsBag learner adapter
#'
#' Creates a lightweight model-engine adapter used by \code{OmicsBag}. The
#' adapter separates the bagging/inference framework from the underlying
#' machine-learning implementation. A learner must provide fitting, prediction,
#' and selected-feature extraction. Feature importance and biological-prior
#' support are optional capabilities. Learners that can accept zero penalty
#' factors for adjustment covariates must additionally declare
#' \code{unpenalized_covariates=TRUE}.
#'
#' The current reference implementation is \code{omicsbag_glmnet()}. Alternative
#' algorithms can be supported by implementing the same adapter contract rather
#' than adding learner-specific branches to \code{OmicsBag}.
#'
#' @param id Unique non-empty learner identifier.
#' @param fit Function with arguments compatible with
#'   \code{function(x, y, family, foldid, nfolds, penalty_factor, control, seed)}.
#'   It must return the fitted native model object. \code{seed} is a
#'   framework-derived per-bootstrap seed that stochastic engines may forward
#'   to their native fitting routine. When \code{internal_cv=FALSE},
#'   \code{foldid} and \code{nfolds} are passed as \code{NULL}.
#' @param predict Function with arguments compatible with
#'   \code{function(model, newx, family, prediction_type, control)}. For OOB
#'   weighting, predictions must follow the OmicsBag family contract: positive-
#'   class probabilities for binomial; class-probability matrices for
#'   multinomial whose columns are uniquely named with the internally encoded
#'   class labels; response-scale predictions for gaussian/poisson/mgaussian;
#'   and risk/link scores for Cox models.
#' @param selected_features Function with arguments compatible with
#'   \code{function(model, feature_names, family, control)} and returning a
#'   character subset of \code{feature_names}. OmicsBag requires this extractor
#'   because bagging votes are defined from selected feature panels. Learners
#'   that are intrinsically dense (for example tree ensembles) should implement
#'   a deterministic panel rule in the adapter, such as a documented importance
#'   threshold or top-k rule, rather than returning every feature automatically.
#' @param feature_importance Optional function with arguments compatible with
#'   \code{function(model, feature_names, family, control)} returning a named
#'   finite numeric vector. Higher values should indicate greater importance.
#' @param apply_feature_prior Optional function compatible with
#'   \code{function(prior_weights, strength, feature_names, control)}. It maps
#'   bounded biological-prior weights into learner-native fit inputs and must
#'   return a list containing \code{penalty_factor} (possibly NULL),
#'   \code{control}, and optional \code{metadata}. If omitted for a learner
#'   with \code{feature_prior=TRUE}, OmicsBag uses the default penalty-factor
#'   mapping.
#' @param capabilities Named list declaring supported families and optional
#'   capabilities. \code{feature_prior} declares feature-level prior support;
#'   \code{feature_prior_type} documents how the learner consumes it
#'   (for example \code{"penalty"}, \code{"split_sampling"}, or
#'   \code{"feature_sampling"}). \code{unpenalized_covariates} means the
#'   learner also accepts zero penalty factors for adjustment covariates.
#'   Supported fields are \code{families}, \code{feature_prior},
#'   \code{feature_prior_type}, \code{unpenalized_covariates},
#'   \code{feature_importance}, \code{oob_performance},
#'   \code{internal_cv}, and positive integer \code{min_features}.
#' @param packages Character vector of packages required by the learner.
#' @param control Uniquely named default learner-control list stored in the specification.
#' @param validate_control Optional function \code{function(control)} that validates
#'   and returns the learner-specific control list. This keeps engine-specific
#'   parameter validation inside the adapter rather than in \code{OmicsBag()} itself.
#'
#' @return An object of class \code{omicsbag_learner}.
#' @export
#'
#' @examples
#' glmnet_learner <- omicsbag_glmnet()
#' omicsbag_learner_capabilities(glmnet_learner)
#'
#' \dontrun{
#' custom <- omicsbag_learner(
#'   id = "my_sparse_model",
#'   fit = function(x, y, family, foldid, nfolds, penalty_factor, control, seed) {
#'     # return a fitted native model
#'   },
#'   predict = function(model, newx, family, prediction_type, control) {
#'     # return standardized predictions
#'   },
#'   selected_features = function(model, feature_names, family, control) {
#'     # return a character subset of feature_names
#'   },
#'   capabilities = list(
#'     families = c("binomial", "gaussian"),
#'     feature_prior = FALSE,
#'     unpenalized_covariates = FALSE,
#'     oob_performance = TRUE,
#'     internal_cv = FALSE
#'   )
#' )
#' }
omicsbag_learner <- function(id, fit, predict, selected_features,
                              feature_importance = NULL,
                              apply_feature_prior = NULL,
                              capabilities,
                              packages = character(),
                              control = list(),
                              validate_control = NULL) {
  if (!is.character(id) || length(id) != 1L || is.na(id) || !nzchar(id)) {
    stop("id must be one non-empty character value.", call. = FALSE)
  }
  required_functions <- list(
    fit = fit, predict = predict, selected_features = selected_features
  )
  invalid <- names(required_functions)[
    !vapply(required_functions, is.function, logical(1))
  ]
  if (length(invalid)) {
    stop("Learner method(s) must be functions: ",
         paste(invalid, collapse = ", "), call. = FALSE)
  }
  .validate_omicsbag_learner_method(
    fit, "fit", c("x", "y", "family", "foldid", "nfolds", "penalty_factor", "control", "seed")
  )
  .validate_omicsbag_learner_method(
    predict, "predict", c("model", "newx", "family", "prediction_type", "control")
  )
  .validate_omicsbag_learner_method(
    selected_features, "selected_features",
    c("model", "feature_names", "family", "control")
  )
  if (!is.null(feature_importance) && !is.function(feature_importance)) {
    stop("feature_importance must be NULL or a function.", call. = FALSE)
  }
  if (!is.null(feature_importance)) {
    .validate_omicsbag_learner_method(
      feature_importance, "feature_importance",
      c("model", "feature_names", "family", "control")
    )
  }
  if (!is.null(apply_feature_prior) && !is.function(apply_feature_prior)) {
    stop("apply_feature_prior must be NULL or a function.", call. = FALSE)
  }
  if (!is.null(apply_feature_prior)) {
    .validate_omicsbag_learner_method(
      apply_feature_prior, "apply_feature_prior",
      c("prior_weights", "strength", "feature_names", "control")
    )
  }
  if (!is.null(validate_control) && !is.function(validate_control)) {
    stop("validate_control must be NULL or a function.", call. = FALSE)
  }
  if (!is.null(validate_control)) {
    .validate_omicsbag_learner_method(validate_control, "validate_control", "control")
  }
  if (!is.character(packages) || anyNA(packages) || any(!nzchar(packages)) ||
      anyDuplicated(packages)) {
    stop("packages must contain unique non-empty package names.", call. = FALSE)
  }
  capabilities <- .validate_omicsbag_learner_capabilities(
    capabilities, has_importance = !is.null(feature_importance)
  )
  if (isTRUE(capabilities$feature_prior) && is.null(apply_feature_prior)) {
    if (!identical(capabilities$feature_prior_type, "penalty")) {
      stop(
        "Learners with feature_prior_type='", capabilities$feature_prior_type,
        "' must provide apply_feature_prior().", call. = FALSE
      )
    }
    apply_feature_prior <- function(prior_weights, strength, feature_names, control) {
      list(
        penalty_factor = prior_to_penalty(prior_weights),
        control = control,
        metadata = list(type = "penalty", strength = strength)
      )
    }
  }
  control <- .validate_omicsbag_learner_control(control)
  if (!is.null(validate_control)) {
    control <- validate_control(control)
    control <- .validate_omicsbag_learner_control(control)
  }
  structure(
    list(
      id = id,
      fit = fit,
      predict = predict,
      selected_features = selected_features,
      feature_importance = feature_importance,
      apply_feature_prior = apply_feature_prior,
      capabilities = capabilities,
      packages = packages,
      control = control,
      validate_control = validate_control
    ),
    class = "omicsbag_learner"
  )
}

#' Print an OmicsBag learner adapter
#'
#' @param x An \code{omicsbag_learner} object.
#' @param ... Unused.
#' @return \code{x}, invisibly.
#' @export
print.omicsbag_learner <- function(x, ...) {
  x <- .resolve_omicsbag_learner(x)
  cat("<omicsbag_learner:", x$id, ">\n")
  cat("  families:", paste(x$capabilities$families, collapse = ", "), "\n")
  flags <- setdiff(names(x$capabilities), "families")
  cat("  capabilities:",
      paste(paste0(flags, "=", unlist(x$capabilities[flags], use.names = FALSE)),
            collapse = ", "), "\n")
  invisible(x)
}

#' Inspect OmicsBag learner capabilities
#'
#' @param learner An \code{omicsbag_learner} object.
#' @return Named capability list.
#' @export
omicsbag_learner_capabilities <- function(learner) {
  learner <- .resolve_omicsbag_learner(learner)
  learner$capabilities
}

#' Apply bounded biological-prior weights through a learner adapter
#'
#' Maps a common OmicsBag prior-weight vector into learner-native fitting
#' inputs. The prior layer defines the biological weights; the learner adapter
#' decides whether they become penalty factors, feature-sampling weights,
#' split-selection weights, feature scaling, or another documented mechanism.
#'
#' @param learner \code{"glmnet"} or an \code{omicsbag_learner}.
#' @param prior_weights Named finite strictly positive prior weights.
#' @param strength Non-negative strength associated with this prior candidate.
#'   The supplied \code{prior_weights} are already the final strength-adjusted
#'   OmicsBag weights; adapters must not apply the strength a second time. The
#'   scalar is provided for engine metadata or native APIs that need to record
#'   the selected tuning value.
#' @param feature_names Feature order required by the learner.
#' @param control Optional learner-control overrides.
#' @return A list with \code{penalty_factor}, \code{control}, and
#'   \code{metadata}. The returned validated \code{control} is propagated into
#'   subsequent bootstrap fitting and OOB prediction, allowing non-penalty prior
#'   mechanisms to be implemented entirely inside the learner adapter.
#' @export
omicsbag_learner_apply_feature_prior <- function(learner = "glmnet",
                                                  prior_weights, strength = 1,
                                                  feature_names = names(prior_weights),
                                                  control = NULL) {
  learner <- .resolve_omicsbag_learner(learner)
  if (!isTRUE(learner$capabilities$feature_prior) ||
      is.null(learner$apply_feature_prior)) {
    stop("This learner does not declare feature-prior support.", call. = FALSE)
  }
  if (!is.numeric(prior_weights) || !length(prior_weights) ||
      any(!is.finite(prior_weights)) || any(prior_weights <= 0)) {
    stop("prior_weights must be a non-empty finite strictly positive numeric vector.",
         call. = FALSE)
  }
  if (!is.character(feature_names) || length(feature_names) != length(prior_weights) ||
      anyNA(feature_names) || any(!nzchar(feature_names)) || anyDuplicated(feature_names)) {
    stop("feature_names must uniquely identify every prior weight.", call. = FALSE)
  }
  if (!is.null(names(prior_weights))) {
    if (anyNA(names(prior_weights)) || any(!nzchar(names(prior_weights))) ||
        anyDuplicated(names(prior_weights)) ||
        !setequal(names(prior_weights), feature_names)) {
      stop("Named prior_weights must uniquely and exactly match feature_names.",
           call. = FALSE)
    }
    prior_weights <- prior_weights[feature_names]
  } else {
    names(prior_weights) <- feature_names
  }
  if (!is.numeric(strength) || length(strength) != 1L ||
      !is.finite(strength) || strength < 0) {
    stop("strength must be one finite non-negative number.", call. = FALSE)
  }
  control <- .merge_omicsbag_learner_control(learner, control)
  applied <- learner$apply_feature_prior(
    prior_weights = prior_weights, strength = strength,
    feature_names = feature_names, control = control
  )
  if (!is.list(applied)) {
    stop("apply_feature_prior() must return a list.", call. = FALSE)
  }
  if (is.null(applied$control)) applied$control <- control
  applied$control <- .validate_omicsbag_learner_control(applied$control)
  if (!is.null(learner$validate_control)) {
    applied$control <- learner$validate_control(applied$control)
    applied$control <- .validate_omicsbag_learner_control(applied$control)
  }
  if (!is.null(applied$penalty_factor)) {
    pf <- applied$penalty_factor
    if (!is.numeric(pf) || length(pf) != length(feature_names) ||
        any(!is.finite(pf)) || any(pf < 0)) {
      stop("apply_feature_prior() returned an invalid penalty_factor.", call. = FALSE)
    }
    if (!is.null(names(pf))) {
      if (anyNA(names(pf)) || any(!nzchar(names(pf))) ||
          anyDuplicated(names(pf)) || !setequal(names(pf), feature_names)) {
        stop(
          "Named penalty_factor returned by apply_feature_prior() must uniquely and exactly match feature_names.",
          call. = FALSE
        )
      }
      pf <- pf[feature_names]
    }
    if (any(!is.finite(pf))) {
      stop("apply_feature_prior() produced non-finite penalty factors after alignment.",
           call. = FALSE)
    }
    if (any(pf == 0) &&
        !isTRUE(learner$capabilities$unpenalized_covariates)) {
      stop(
        "Zero penalty factors returned by apply_feature_prior() require ",
        "learner capability unpenalized_covariates=TRUE.",
        call. = FALSE
      )
    }
    names(pf) <- feature_names
    applied$penalty_factor <- pf
  }
  if (is.null(applied$metadata)) applied$metadata <- list()
  applied$metadata$feature_prior_type <- learner$capabilities$feature_prior_type
  applied
}

#' Fit a model through an OmicsBag learner adapter
#'
#' Fits one learner model and returns a self-contained \code{omicsbag_model_fit}
#' object. This low-level interface is intended for adapter testing and for
#' using an OmicsBag learner outside the bagging workflow.
#'
#' @param learner \code{"glmnet"} (default) or an \code{omicsbag_learner}.
#' @param x Finite numeric samples-by-features matrix with unique column names.
#' @param y Outcome object with one row/value per sample using OmicsBag's internal encoding: 0/1 for binomial, consecutive 1..K labels for multinomial, a two-column time/status matrix or Surv object for Cox, and numeric response data otherwise.
#' @param family One OmicsBag outcome family supported by the learner.
#' @param foldid Optional learner-internal CV fold assignment. If omitted for a
#'   learner with \code{internal_cv=TRUE}, OmicsBag constructs folds.
#' @param nfolds Number of internal CV folds when \code{internal_cv=TRUE}.
#' @param penalty_factor Optional non-negative feature penalty vector. Supplying
#'   positive feature-specific penalties requires \code{feature_prior=TRUE};
#'   zero values additionally require \code{unpenalized_covariates=TRUE}.
#' @param control Optional uniquely named control overrides merged with the learner specification defaults.
#' @param seed Optional integer seed isolated from the caller's RNG state.
#' @return An object of class \code{omicsbag_model_fit}.
#' @export
omicsbag_learner_fit <- function(learner = "glmnet", x, y, family,
                                 foldid = NULL, nfolds = 4L,
                                 penalty_factor = NULL,
                                 control = NULL, seed = NULL) {
  learner <- .resolve_omicsbag_learner(learner)
  .check_omicsbag_learner_packages(learner)
  control <- .merge_omicsbag_learner_control(learner, control)
  seed <- .validate_omicsbag_seed(seed)
  family <- match.arg(
    family,
    c("gaussian", "binomial", "poisson", "multinomial", "cox", "mgaussian")
  )
  if (!family %in% learner$capabilities$families) {
    stop("Learner '", learner$id, "' does not support family='", family, "'.",
         call. = FALSE)
  }
  x <- .validate_omicsbag_learner_matrix(x, "x")
  if (ncol(x) < learner$capabilities$min_features) {
    stop(
      "Learner '", learner$id, "' requires at least ",
      learner$capabilities$min_features, " feature(s).", call. = FALSE
    )
  }
  y <- .validate_omicsbag_public_outcome(y, family, nrow(x))
  if (!is.null(penalty_factor)) {
    if (!isTRUE(learner$capabilities$feature_prior)) {
      stop("This learner does not declare feature_prior capability.",
           call. = FALSE)
    }
    if (!is.numeric(penalty_factor) || length(penalty_factor) != ncol(x) ||
        any(!is.finite(penalty_factor)) || any(penalty_factor < 0)) {
      stop("penalty_factor must be finite, non-negative, and match ncol(x).",
           call. = FALSE)
    }
    if (any(penalty_factor == 0) &&
        !isTRUE(learner$capabilities$unpenalized_covariates)) {
      stop(
        "Zero penalty factors require learner capability unpenalized_covariates=TRUE.",
        call. = FALSE
      )
    }
    if (!is.null(names(penalty_factor))) {
      if (anyNA(names(penalty_factor)) || any(!nzchar(names(penalty_factor))) ||
          anyDuplicated(names(penalty_factor)) ||
          !setequal(names(penalty_factor), colnames(x))) {
        stop("Named penalty_factor must uniquely and exactly match colnames(x).",
             call. = FALSE)
      }
      penalty_factor <- penalty_factor[colnames(x)]
    }
  }
  if (isTRUE(learner$capabilities$internal_cv)) {
    nfolds <- .validate_omicsbag_integer(nfolds, "nfolds", minimum = 3L)
    if (is.null(foldid)) {
      foldid <- .make_omicsbag_foldid(y, family, nfolds, seed, groups = NULL)
    } else {
      if (!is.numeric(foldid) || length(foldid) != nrow(x) ||
          any(!is.finite(foldid)) || any(foldid != as.integer(foldid)) ||
          length(unique(foldid)) < 3L) {
        stop(
          "foldid must contain integer fold labels for every row with at least three folds.",
          call. = FALSE
        )
      }
      foldid <- match(as.integer(foldid), sort(unique(as.integer(foldid))))
      nfolds <- length(unique(foldid))
    }
  } else {
    foldid <- NULL
    nfolds <- NULL
  }
  native_model <- .omicsbag_learner_fit(
    learner = learner, x = x, y = y, family = family,
    foldid = foldid, nfolds = nfolds, penalty_factor = penalty_factor,
    control = control, seed = seed
  )
  structure(
    list(
      learner = learner,
      model = native_model,
      family = family,
      feature_names = colnames(x),
      control = control,
      class_labels = if (family %in% c("binomial", "multinomial")) {
        sort(unique(as.character(as.vector(y))))
      } else NULL,
      response_count = if (family == "mgaussian") ncol(as.matrix(y)) else 1L
    ),
    class = "omicsbag_model_fit"
  )
}

#' Print a fitted OmicsBag learner model
#'
#' @param x An \code{omicsbag_model_fit} object.
#' @param ... Unused.
#' @return \code{x}, invisibly.
#' @export
print.omicsbag_model_fit <- function(x, ...) {
  .validate_omicsbag_model_fit(x)
  cat("<omicsbag_model_fit:", x$learner$id, ">\n")
  cat("  family:", x$family, "\n")
  cat("  features:", length(x$feature_names), "\n")
  invisible(x)
}

#' Predict from a fitted OmicsBag learner model
#'
#' @param object An \code{omicsbag_model_fit} returned by
#'   \code{omicsbag_learner_fit()}.
#' @param newx Finite numeric samples-by-features matrix. Its columns must
#'   exactly match the training features; order is corrected automatically.
#' @param prediction_type Optional learner prediction type. OmicsBag defaults
#'   to \code{"response"} except for Cox models, which default to \code{"link"}.
#' @return Standardized predictions: a numeric vector for scalar-response
#'   families, a samples-by-classes probability matrix for multinomial, or a
#'   samples-by-responses matrix for mgaussian.
#' @export
omicsbag_learner_predict <- function(object, newx, prediction_type = NULL) {
  .validate_omicsbag_model_fit(object)
  newx <- .validate_omicsbag_learner_matrix(newx, "newx")
  if (!setequal(colnames(newx), object$feature_names)) {
    stop("newx columns must exactly match the features used to fit the model.",
         call. = FALSE)
  }
  newx <- newx[, object$feature_names, drop = FALSE]
  if (is.null(prediction_type)) {
    prediction_type <- if (object$family == "cox") "link" else "response"
  }
  if (!is.character(prediction_type) || length(prediction_type) != 1L ||
      is.na(prediction_type) || !nzchar(prediction_type)) {
    stop("prediction_type must be one non-empty character value.",
         call. = FALSE)
  }
  prediction <- .omicsbag_learner_predict(
    object$learner, object$model, newx, object$family,
    prediction_type, object$control
  )
  if (object$family == "multinomial") {
    expected <- object$class_labels
    if (length(expected) != ncol(prediction) ||
        !setequal(colnames(prediction), expected)) {
      stop(
        "Multinomial prediction columns must exactly match the fitted class labels: ",
        paste(expected, collapse = ", "), call. = FALSE
      )
    }
    prediction <- prediction[, expected, drop = FALSE]
  }
  prediction
}

#' Predict from an \code{omicsbag_model_fit}
#'
#' @param object An \code{omicsbag_model_fit}.
#' @param newdata Finite numeric samples-by-features matrix.
#' @param ... Additional arguments passed to \code{omicsbag_learner_predict()}.
#' @return Standardized predictions.
#' @export
predict.omicsbag_model_fit <- function(object, newdata, ...) {
  omicsbag_learner_predict(object, newdata, ...)
}

#' Extract selected features from a fitted OmicsBag learner model
#'
#' This extractor operates on one fitted learner model. It is distinct from
#' \code{omicsbag_selected_features()}, which selects a panel from a completed
#' OmicsBag bagging result.
#'
#' @param object An \code{omicsbag_model_fit}.
#' @return Character vector of selected features.
#' @export
omicsbag_learner_selected_features <- function(object) {
  .validate_omicsbag_model_fit(object)
  .omicsbag_learner_selected_features(
    object$learner, object$model, object$feature_names,
    object$family, object$control
  )
}

#' Extract feature importance from a fitted OmicsBag learner model
#'
#' @param object An \code{omicsbag_model_fit}.
#' @return Named numeric feature-importance vector.
#' @export
omicsbag_learner_feature_importance <- function(object) {
  .validate_omicsbag_model_fit(object)
  .omicsbag_learner_feature_importance(
    object$learner, object$model, object$feature_names,
    object$family, object$control
  )
}

.validate_omicsbag_glmnet_control <- function(control) {
  control <- .validate_omicsbag_learner_control(control)
  allowed <- c(
    "alpha", "lambda_type", "cox_ties", "alpha_grid", "alpha_selection",
    "alpha_stability_replicates", "alpha_stability_top_k",
    "alpha_stability_min_valid_rate"
  )
  unknown <- setdiff(names(control), allowed)
  if (length(unknown)) {
    stop(
      "Unknown glmnet learner control field(s): ",
      paste(unknown, collapse = ", "), call. = FALSE
    )
  }
  alpha <- if (is.null(control$alpha)) 1 else control$alpha
  if (!is.numeric(alpha) || length(alpha) != 1L || !is.finite(alpha) ||
      alpha <= 0 || alpha > 1) {
    stop("glmnet control 'alpha' must be one finite number in (0, 1].",
         call. = FALSE)
  }
  lambda_type <- if (is.null(control$lambda_type)) "lambda.min" else control$lambda_type
  lambda_type <- match.arg(lambda_type, c("lambda.1se", "lambda.min"))
  cox_ties <- if (is.null(control$cox_ties)) "efron" else control$cox_ties
  cox_ties <- match.arg(cox_ties, c("efron", "breslow"))

  alpha_grid <- control$alpha_grid
  if (!is.null(alpha_grid)) {
    if (!is.numeric(alpha_grid) || !length(alpha_grid) ||
        any(!is.finite(alpha_grid)) || any(alpha_grid <= 0 | alpha_grid > 1)) {
      stop("glmnet control 'alpha_grid' must contain finite values in (0, 1].",
           call. = FALSE)
    }
    alpha_grid <- sort(unique(as.numeric(alpha_grid)))
    alpha_selection <- if (is.null(control$alpha_selection)) {
      "cv.1se"
    } else {
      match.arg(control$alpha_selection, c("cv.1se", "cv.min", "stability.1se"))
    }
    if (identical(alpha_selection, "stability.1se")) {
      stability_replicates <- if (is.null(control$alpha_stability_replicates)) 30L else
        control$alpha_stability_replicates
      stability_top_k <- if (is.null(control$alpha_stability_top_k)) 20L else
        control$alpha_stability_top_k
      stability_min_valid_rate <- if (is.null(control$alpha_stability_min_valid_rate)) 0.8 else
        control$alpha_stability_min_valid_rate
      if (!is.numeric(stability_replicates) || length(stability_replicates) != 1L ||
          !is.finite(stability_replicates) || stability_replicates < 2 ||
          stability_replicates != as.integer(stability_replicates)) {
        stop("alpha_stability_replicates must be one integer >= 2.", call. = FALSE)
      }
      if (!is.numeric(stability_top_k) || length(stability_top_k) != 1L ||
          !is.finite(stability_top_k) || stability_top_k < 1 ||
          stability_top_k != as.integer(stability_top_k)) {
        stop("alpha_stability_top_k must be one positive integer.", call. = FALSE)
      }
      if (!is.numeric(stability_min_valid_rate) ||
          length(stability_min_valid_rate) != 1L ||
          !is.finite(stability_min_valid_rate) ||
          stability_min_valid_rate < 0 || stability_min_valid_rate > 1) {
        stop("alpha_stability_min_valid_rate must be one number in [0, 1].",
             call. = FALSE)
      }
      stability_replicates <- as.integer(stability_replicates)
      stability_top_k <- as.integer(stability_top_k)
    } else {
      stability_replicates <- NULL
      stability_top_k <- NULL
      stability_min_valid_rate <- NULL
    }
  } else {
    alpha_selection <- NULL
    stability_replicates <- NULL
    stability_top_k <- NULL
    stability_min_valid_rate <- NULL
  }

  list(
    alpha = as.numeric(alpha),
    lambda_type = lambda_type,
    cox_ties = cox_ties,
    alpha_grid = alpha_grid,
    alpha_selection = alpha_selection,
    alpha_stability_replicates = stability_replicates,
    alpha_stability_top_k = stability_top_k,
    alpha_stability_min_valid_rate = stability_min_valid_rate
  )
}

#' glmnet learner adapter for OmicsBag
#'
#' Reference learner implementation backed by \code{glmnet::cv.glmnet}. It
#' supports all currently implemented OmicsBag outcome families, OOB prediction,
#' feature-prior penalty factors, alpha-grid tuning, and biological-prior
#' strength CV.
#'
#' @param alpha Elastic Net mixing parameter in \code{(0, 1]}; 1 is LASSO.
#' @param lambda_type Operating point, \code{"lambda.min"} (default) or
#'   \code{"lambda.1se"}.
#' @param cox_ties Cox tie handling, \code{"efron"} or \code{"breslow"}.
#' @param alpha_grid Optional candidate Elastic Net alpha values in \code{(0,1]}.
#'   When supplied, OmicsBag tunes alpha on the training data before bagging.
#' @param alpha_selection Alpha-grid selection rule: \code{"cv.1se"},
#'   \code{"cv.min"}, or \code{"stability.1se"}.
#' @param alpha_stability_replicates Training-only bootstrap replicates used by
#'   \code{"stability.1se"}.
#' @param alpha_stability_top_k Top-k ranking size used by stability tuning.
#' @param alpha_stability_min_valid_rate Minimum valid bootstrap fraction for
#'   stability tuning.
#' @return An object of class \code{omicsbag_learner}.
#' @export
omicsbag_glmnet <- function(alpha = 1, lambda_type = "lambda.min",
                            cox_ties = "efron", alpha_grid = NULL,
                            alpha_selection = c("cv.1se", "cv.min", "stability.1se"),
                            alpha_stability_replicates = 30L,
                            alpha_stability_top_k = 20L,
                            alpha_stability_min_valid_rate = 0.8) {
  control <- .validate_omicsbag_glmnet_control(list(
    alpha = alpha,
    lambda_type = lambda_type,
    cox_ties = cox_ties,
    alpha_grid = alpha_grid,
    alpha_selection = alpha_selection,
    alpha_stability_replicates = alpha_stability_replicates,
    alpha_stability_top_k = alpha_stability_top_k,
    alpha_stability_min_valid_rate = alpha_stability_min_valid_rate
  ))
  glmnet_fit <- function(x, y, family, foldid, nfolds, penalty_factor, control, seed) {
    control <- .validate_omicsbag_glmnet_control(control)
    alpha <- if (is.null(control$alpha)) 1 else control$alpha
    cox_ties <- if (is.null(control$cox_ties)) "efron" else control$cox_ties

    # A one-feature CEP panel is a legitimate selector output. glmnet/cv.glmnet
    # may impose one-column restrictions, so for
    # the package's primary binary-classification use case we use an explicit
    # univariate logistic fallback rather than treating the panel as invalid.
    if (ncol(x) == 1L && identical(family, "binomial")) {
      if (!is.null(penalty_factor) &&
          (length(penalty_factor) != 1L || !isTRUE(all.equal(as.numeric(penalty_factor), 1)))) {
        stop(
          "Single-feature binomial fallback cannot preserve a non-unit penalty_factor. ",
          "Use an unweighted single feature or provide a learner adapter with explicit ",
          "single-feature penalization semantics.", call. = FALSE
        )
      }
      yy <- as.numeric(as.matrix(y)[, 1L])
      xx <- as.numeric(x[, 1L])
      fit <- stats::glm(
        formula = stats::as.formula("yy ~ xx"),
        data = data.frame(yy = yy, xx = xx),
        family = stats::binomial()
      )
      return(structure(
        list(
          fit = fit,
          feature_name = colnames(x)[1L],
          fallback = "univariate_logistic"
        ),
        class = c("omicsbag_single_binomial_glm", "list")
      ))
    }

    args <- list(
      x = x, y = y, family = family,
      alpha = alpha, nfolds = nfolds, foldid = foldid
    )
    if (identical(family, "cox")) args$cox.ties <- cox_ties
    if (!is.null(penalty_factor)) args$penalty.factor <- penalty_factor
    do.call(.fit_cv_glmnet, args)
  }

  glmnet_predict <- function(model, newx, family, prediction_type, control) {
    control <- .validate_omicsbag_glmnet_control(control)
    if (inherits(model, "omicsbag_single_binomial_glm")) {
      pred_type <- if (identical(prediction_type, "link")) "link" else "response"
      return(as.numeric(stats::predict(
        model$fit, newdata = data.frame(xx = as.numeric(newx[, 1L])),
        type = pred_type
      )))
    }
    lambda_type <- if (is.null(control$lambda_type)) {
      "lambda.min"
    } else {
      control$lambda_type
    }
    stats::predict(
      model, newx = newx, s = lambda_type, type = prediction_type
    )
  }

  glmnet_selected <- function(model, feature_names, family, control) {
    control <- .validate_omicsbag_glmnet_control(control)
    if (inherits(model, "omicsbag_single_binomial_glm")) {
      beta <- suppressWarnings(as.numeric(stats::coef(model$fit)[2L]))
      if (length(beta) == 1L && is.finite(beta) && beta != 0) {
        return(intersect(model$feature_name, feature_names))
      }
      return(character())
    }
    lambda_type <- if (is.null(control$lambda_type)) {
      "lambda.min"
    } else {
      control$lambda_type
    }
    coefficient <- stats::coef(model, s = lambda_type)
    selected <- character()
    if (is.list(coefficient)) {
      for (piece in coefficient) {
        coefficient_names <- rownames(piece)
        if (is.null(coefficient_names)) {
          coefficient_names <- rownames(as.matrix(piece))
        }
        selected <- union(
          selected,
          coefficient_names[as.numeric(piece) != 0]
        )
      }
    } else {
      coefficient_names <- rownames(coefficient)
      if (is.null(coefficient_names)) {
        coefficient_names <- rownames(as.matrix(coefficient))
      }
      selected <- coefficient_names[as.numeric(coefficient) != 0]
    }
    intersect(setdiff(selected, "(Intercept)"), feature_names)
  }

  glmnet_importance <- function(model, feature_names, family, control) {
    control <- .validate_omicsbag_glmnet_control(control)
    if (inherits(model, "omicsbag_single_binomial_glm")) {
      importance <- stats::setNames(rep(0, length(feature_names)), feature_names)
      beta <- suppressWarnings(as.numeric(stats::coef(model$fit)[2L]))
      if (length(beta) == 1L && is.finite(beta) && model$feature_name %in% feature_names) {
        importance[model$feature_name] <- abs(beta)
      }
      return(sort(importance, decreasing = TRUE))
    }
    lambda_type <- if (is.null(control$lambda_type)) {
      "lambda.min"
    } else {
      control$lambda_type
    }
    coefficient <- stats::coef(model, s = lambda_type)
    importance <- stats::setNames(rep(0, length(feature_names)), feature_names)
    pieces <- if (is.list(coefficient)) coefficient else list(coefficient)
    for (piece in pieces) {
      coefficient_names <- rownames(piece)
      if (is.null(coefficient_names)) coefficient_names <- rownames(as.matrix(piece))
      values <- abs(as.numeric(piece))
      keep <- coefficient_names %in% feature_names
      if (any(keep)) {
        importance[coefficient_names[keep]] <- pmax(
          importance[coefficient_names[keep]], values[keep]
        )
      }
    }
    sort(importance, decreasing = TRUE)
  }

  glmnet_apply_prior <- function(prior_weights, strength, feature_names, control) {
    prior_weights <- prior_weights[feature_names]
    list(
      penalty_factor = prior_to_penalty(prior_weights),
      control = control,
      metadata = list(type = "penalty", strength = strength)
    )
  }

  adapter <- omicsbag_learner(
    id = "glmnet",
    fit = glmnet_fit,
    predict = glmnet_predict,
    selected_features = glmnet_selected,
    feature_importance = glmnet_importance,
    apply_feature_prior = glmnet_apply_prior,
    capabilities = list(
      families = c(
        "gaussian", "binomial", "poisson", "multinomial", "cox", "mgaussian"
      ),
      feature_prior = TRUE,
      feature_prior_type = "penalty",
      unpenalized_covariates = TRUE,
      feature_importance = TRUE,
      oob_performance = TRUE,
      internal_cv = TRUE,
      min_features = 1L
    ),
    packages = "glmnet",
    control = control,
    validate_control = .validate_omicsbag_glmnet_control
  )
  class(adapter) <- c("omicsbag_glmnet_learner", class(adapter))
  adapter
}

.resolve_omicsbag_learner <- function(learner) {
  if (is.character(learner)) {
    if (length(learner) != 1L || is.na(learner) || !identical(learner, "glmnet")) {
      stop(
        "The only built-in learner string is 'glmnet'; alternative engines must be supplied as an omicsbag_learner adapter.",
        call. = FALSE
      )
    }
    learner <- omicsbag_glmnet()
  }
  if (!inherits(learner, "omicsbag_learner") || !is.list(learner)) {
    stop(
      "learner must be 'glmnet' or an object created by omicsbag_learner().",
      call. = FALSE
    )
  }
  validated <- omicsbag_learner(
    id = learner$id,
    fit = learner$fit,
    predict = learner$predict,
    selected_features = learner$selected_features,
    feature_importance = learner$feature_importance,
    apply_feature_prior = learner$apply_feature_prior,
    capabilities = learner$capabilities,
    packages = learner$packages,
    control = learner$control,
    validate_control = learner$validate_control
  )
  if (inherits(learner, "omicsbag_glmnet_learner")) {
    class(validated) <- c("omicsbag_glmnet_learner", class(validated))
  }
  validated
}

.validate_omicsbag_learner_control <- function(control) {
  if (!is.list(control)) {
    stop("learner_control must be a list.", call. = FALSE)
  }
  if (length(control)) {
    if (is.null(names(control)) || anyNA(names(control)) ||
        any(!nzchar(names(control))) || anyDuplicated(names(control))) {
      stop("learner_control must be a uniquely named list.", call. = FALSE)
    }
  }
  control
}

.merge_omicsbag_learner_control <- function(learner, control = NULL) {
  base <- .validate_omicsbag_learner_control(
    if (is.null(learner$control)) list() else learner$control
  )
  if (is.null(control)) return(base)
  override <- .validate_omicsbag_learner_control(control)
  if (!length(override)) return(base)
  base[names(override)] <- override
  if (!is.null(learner$validate_control)) {
    base <- learner$validate_control(base)
    base <- .validate_omicsbag_learner_control(base)
  }
  base
}

.check_omicsbag_learner_packages <- function(learner) {
  missing <- learner$packages[
    !vapply(learner$packages, requireNamespace, logical(1), quietly = TRUE)
  ]
  if (length(missing)) {
    stop(
      "Learner '", learner$id, "' requires missing package(s): ",
      paste(missing, collapse = ", "), call. = FALSE
    )
  }
  if (inherits(learner, "omicsbag_glmnet_learner")) {
    .require_omicsbag_glmnet()
  }
  invisible(TRUE)
}

.validate_omicsbag_learner_matrix <- function(x, name) {
  x <- as.matrix(x)
  if (!is.numeric(x) || !nrow(x) || !ncol(x) || any(!is.finite(x)) ||
      is.null(colnames(x)) || anyNA(colnames(x)) ||
      any(!nzchar(colnames(x))) || anyDuplicated(colnames(x))) {
    stop(
      name, " must be a finite numeric matrix with unique non-empty column names.",
      call. = FALSE
    )
  }
  x
}

.validate_omicsbag_public_outcome <- function(y, family, n) {
  if (inherits(y, "Surv")) {
    if (family != "cox" || nrow(y) != n || anyNA(y)) {
      stop("A Surv outcome is valid only for family='cox' with one row per sample and no missing values.",
           call. = FALSE)
    }
    return(y)
  }

  if (family == "mgaussian") {
    y <- as.matrix(y)
    if (!is.numeric(y) || nrow(y) != n || ncol(y) < 2L ||
        any(!is.finite(y))) {
      stop("mgaussian y must be a finite numeric matrix with at least two responses.",
           call. = FALSE)
    }
    return(y)
  }

  if (family == "cox") {
    y <- if (is.data.frame(y)) as.matrix(y) else y
    if (!is.matrix(y) || nrow(y) != n || ncol(y) != 2L ||
        !is.numeric(y) || any(!is.finite(y))) {
      stop("Cox y must be a finite numeric two-column time/status matrix or a Surv object.",
           call. = FALSE)
    }
    if (any(y[, 1L] < 0) || !all(y[, 2L] %in% c(0, 1)) ||
        sum(y[, 2L] == 1) < 2L) {
      stop("Cox y requires non-negative times, status coded 0/1, and at least two events.",
           call. = FALSE)
    }
    return(y)
  }

  if (is.matrix(y) || is.data.frame(y)) {
    y <- as.matrix(y)
    if (ncol(y) != 1L) {
      stop(family, " y must contain exactly one response column.", call. = FALSE)
    }
    y <- y[, 1L]
  }
  if (length(y) != n || !is.numeric(y) || any(!is.finite(y))) {
    stop(family, " y must be a finite numeric vector with one value per sample.",
         call. = FALSE)
  }
  y <- as.numeric(y)
  if (family == "binomial") {
    if (!setequal(unique(y), c(0, 1))) {
      stop("Binomial learner y must use the internal 0/1 encoding with both classes present.",
           call. = FALSE)
    }
  } else if (family == "multinomial") {
    classes <- sort(unique(y))
    if (length(classes) < 3L || any(y != as.integer(y)) ||
        !identical(classes, as.numeric(seq_along(classes)))) {
      stop("Multinomial learner y must use consecutive internal class labels 1..K with K >= 3.",
           call. = FALSE)
    }
  } else if (family == "poisson" && any(y < 0)) {
    stop("Poisson learner y must be non-negative.", call. = FALSE)
  }
  y
}

.validate_omicsbag_model_fit <- function(object) {
  if (!inherits(object, "omicsbag_model_fit") || !is.list(object) ||
      !inherits(object$learner, "omicsbag_learner") ||
      is.null(object$model) ||
      !is.character(object$family) || length(object$family) != 1L ||
      !is.character(object$feature_names) || !length(object$feature_names) ||
      anyNA(object$feature_names) || any(!nzchar(object$feature_names)) ||
      anyDuplicated(object$feature_names) ||
      !is.list(object$control)) {
    stop("object must be a valid omicsbag_model_fit.", call. = FALSE)
  }
  invisible(TRUE)
}

.omicsbag_learner_fit <- function(learner, x, y, family, foldid, nfolds,
                                  penalty_factor = NULL, control = list(),
                                  seed = NULL) {
  seed <- .validate_omicsbag_seed(seed, "learner fit seed")
  if (!is.null(seed)) {
    had_seed <- exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)
    old_seed <- if (had_seed) get(".Random.seed", envir = .GlobalEnv) else NULL
    set.seed(as.integer(seed))
    on.exit({
      if (had_seed) {
        assign(".Random.seed", old_seed, envir = .GlobalEnv)
      } else if (exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)) {
        rm(".Random.seed", envir = .GlobalEnv)
      }
    }, add = TRUE)
  }
  model <- learner$fit(
    x = x, y = y, family = family, foldid = foldid, nfolds = nfolds,
    penalty_factor = penalty_factor, control = control, seed = seed
  )
  if (is.null(model)) {
    stop("learner$fit() returned NULL instead of a fitted model object.", call. = FALSE)
  }
  model
}

.omicsbag_learner_predict <- function(learner, model, newx, family,
                                      prediction_type, control = list()) {
  prediction <- learner$predict(
    model = model, newx = newx, family = family,
    prediction_type = prediction_type, control = control
  )
  scalar_families <- c("binomial", "gaussian", "poisson", "cox")
  if (family %in% scalar_families) {
    if (is.data.frame(prediction)) prediction <- as.matrix(prediction)
    if (length(prediction) != nrow(newx)) {
      stop(
        "learner$predict() returned ", length(prediction),
        " values for ", nrow(newx), " rows.", call. = FALSE
      )
    }
    prediction <- suppressWarnings(as.numeric(prediction))
    if (any(!is.finite(prediction))) {
      stop("learner$predict() returned non-finite predictions.", call. = FALSE)
    }
    if (family == "binomial") {
      prediction <- .clamp_probability(
        prediction, name = "Binomial learner predictions"
      )
    }
    if (family == "poisson" && any(prediction < 0)) {
      stop("Poisson learner response predictions must be non-negative.", call. = FALSE)
    }
    return(prediction)
  }
  if (family == "multinomial") {
    prediction <- .omicsbag_multinomial_prediction_matrix(prediction)
    if (is.null(prediction) || nrow(prediction) != nrow(newx) || ncol(prediction) < 2L) {
      stop(
        "Multinomial learner predictions must be a valid sample-by-class probability matrix.",
        call. = FALSE
      )
    }
    class_names <- colnames(prediction)
    if (is.null(class_names)) {
      colnames(prediction) <- as.character(seq_len(ncol(prediction)))
    } else if (anyNA(class_names) || any(!nzchar(class_names)) ||
               anyDuplicated(class_names)) {
      stop("Multinomial prediction column names must be unique and non-empty.",
           call. = FALSE)
    }
    return(prediction)
  }
  if (family == "mgaussian") {
    prediction_dim <- dim(prediction)
    if (length(prediction_dim) == 3L && prediction_dim[3L] == 1L) {
      prediction <- prediction[, , 1L, drop = FALSE]
      dim(prediction) <- prediction_dim[1:2]
    } else {
      prediction <- as.matrix(prediction)
    }
    if (!is.numeric(prediction) || nrow(prediction) != nrow(newx) ||
        !ncol(prediction) || any(!is.finite(prediction))) {
      stop(
        "mgaussian learner predictions must be a finite samples-by-responses matrix.",
        call. = FALSE
      )
    }
    return(prediction)
  }
  stop("Unsupported learner prediction family: ", family, call. = FALSE)
}

.omicsbag_learner_selected_features <- function(learner, model, feature_names,
                                                family, control = list()) {
  selected <- learner$selected_features(
    model = model, feature_names = feature_names,
    family = family, control = control
  )
  if (!is.character(selected) || anyNA(selected) || any(!nzchar(selected)) ||
      anyDuplicated(selected)) {
    stop(
      "learner$selected_features() must return unique non-empty feature names.",
      call. = FALSE
    )
  }
  unknown <- setdiff(selected, feature_names)
  if (length(unknown)) {
    stop(
      "learner$selected_features() returned unknown feature(s): ",
      paste(utils::head(unknown, 10L), collapse = ", "), call. = FALSE
    )
  }
  selected
}

.omicsbag_learner_feature_importance <- function(learner, model, feature_names,
                                                 family, control = list()) {
  if (!isTRUE(learner$capabilities$feature_importance) ||
      is.null(learner$feature_importance)) {
    stop("This learner does not expose feature importance.", call. = FALSE)
  }
  importance <- learner$feature_importance(
    model = model, feature_names = feature_names,
    family = family, control = control
  )
  if (!is.numeric(importance) || is.null(names(importance)) ||
      anyNA(names(importance)) || any(!nzchar(names(importance))) ||
      anyDuplicated(names(importance)) || any(!is.finite(importance))) {
    stop(
      "learner$feature_importance() must return a uniquely named finite numeric vector.",
      call. = FALSE
    )
  }
  if (!all(names(importance) %in% feature_names)) {
    stop("learner feature importance contains unknown features.", call. = FALSE)
  }
  importance
}
