# Calculate OOB performance metrics for model weighting
#
# Internal helper functions to calculate performance metrics on Out-of-Bag samples
# for weighted voting in OmicsBag framework.
#
# @param y_oob Vector or matrix of OOB outcomes.
# @param family Character string specifying the model family.
# @param y_inbag In-bag outcomes used only to define null/reference predictions.
# @param pred OOB predictions already produced by the active learner adapter.
# @param oob_score_metric Binary-classification score: \code{"auc"} or \code{"brier"}.
# @param oob_multiclass_metric Multinomial score: \code{"logloss"}, \code{"brier"}, or \code{"accuracy"}.
# @param oob_min_class Minimum OOB count required per class.
# @param oob_min_event Minimum number of OOB events required for Cox scoring.
#
# @return Numeric weight value (non-negative)
#

.validate_oob_positive_integer <- function(x, name) {
  if (!is.numeric(x) || length(x) != 1L || !is.finite(x) ||
      x < 1 || x != as.integer(x)) {
    stop(sprintf("%s must be a positive integer", name), call. = FALSE)
  }
  as.integer(x)
}

.oob_weight_result <- function(weight, valid, reason) {
  result <- as.numeric(weight)[1L]
  if (!is.finite(result) || result < 0) result <- 0
  attr(result, "oob_valid") <- isTRUE(valid)
  attr(result, "oob_failure_reason") <- as.character(reason)[1L]
  result
}

# Calculate AUC for binary classification
.omicsbag_auc <- function(y_true, y_pred) {
  y_true <- as.vector(y_true)
  y_pred <- as.vector(y_pred)
  complete <- is.finite(y_pred) & !is.na(y_true)
  y_true <- y_true[complete]
  y_pred <- y_pred[complete]

  classes <- sort(unique(y_true[!is.na(y_true)]))
  if (length(classes) != 2) {
    return(0.5)
  }

  y_true <- ifelse(y_true == classes[2], 1, 0)

  n_pos <- sum(y_true == 1)
  n_neg <- sum(y_true == 0)

  if (n_pos == 0 || n_neg == 0) {
    return(0.5)  # No discrimination possible
  }

  # Rank predictions
  ranks <- rank(y_pred)
  auc <- (sum(ranks[y_true == 1]) - n_pos * (n_pos + 1) / 2) / (n_pos * n_neg)

  .clamp_probability(auc, name = "OOB AUC")
}

# Brier skill relative to an in-bag prevalence-only null predictor.  The
# reference must be estimated from in-bag outcomes, not from OOB outcomes.
.omicsbag_brier_skill <- function(y_true, y_pred, y_inbag) {
  y_true <- as.vector(y_true)
  y_pred <- as.vector(y_pred)
  y_inbag <- as.vector(y_inbag)
  complete_oob <- is.finite(y_pred) & !is.na(y_true)
  y_true <- y_true[complete_oob]
  y_pred <- pmin(pmax(y_pred[complete_oob], 0), 1)
  classes <- sort(unique(y_true[!is.na(y_true)]))
  if (length(classes) != 2L || !length(y_true)) return(0)
  y_true <- ifelse(y_true == classes[2], 1, 0)
  inbag_classes <- sort(unique(y_inbag[!is.na(y_inbag)]))
  if (length(inbag_classes) != 2L) return(0)
  inbag_binary <- ifelse(y_inbag == inbag_classes[2], 1, 0)
  null_probability <- mean(inbag_binary)
  null_brier <- mean((y_true - null_probability)^2)
  if (!is.finite(null_brier) || null_brier <= 0) return(0)
  model_brier <- mean((y_true - y_pred)^2)
  max(0, 1 - model_brier / null_brier)
}

# Predictive skill relative to the in-bag mean-only model. The reference is
# estimated from training data so the OOB outcomes remain evaluation-only.
.omicsbag_regression_skill <- function(y_true, y_pred, y_inbag) {
  y_true <- as.numeric(y_true)
  y_pred <- as.numeric(y_pred)
  y_inbag <- as.numeric(y_inbag)
  complete <- is.finite(y_true) & is.finite(y_pred)
  y_true <- y_true[complete]
  y_pred <- y_pred[complete]
  inbag_mean <- mean(y_inbag[is.finite(y_inbag)])
  if (!length(y_true) || !is.finite(inbag_mean)) return(0)
  model_error <- sum((y_true - y_pred)^2)
  null_error <- sum((y_true - inbag_mean)^2)
  if (!is.finite(null_error) || null_error <= 0) return(0)
  max(0, 1 - model_error / null_error)
}

# Calculate C-index for survival data using survival::concordance (O(n log n))
.omicsbag_cindex <- function(y_time, y_status, risk_score) {
  complete <- is.finite(y_time) &
    is.finite(y_status) &
    is.finite(risk_score)
  y_time <- y_time[complete]
  y_status <- y_status[complete]
  risk_score <- risk_score[complete]
  if (length(y_time) < 2L) return(NA_real_)
  result <- tryCatch(
    survival::concordance(
      survival::Surv(y_time, y_status) ~ risk_score,
      reverse = TRUE
    ),
    error = function(e) NULL
  )
  if (is.null(result) || !is.finite(result$concordance)) return(NA_real_)
  comparable <- if (!is.null(result$count) &&
                    all(c("concordant", "discordant", "tied.x") %in%
                        names(result$count))) {
    counts <- result$count[c("concordant", "discordant", "tied.x")]
    sum(as.numeric(counts), na.rm = TRUE)
  } else {
    NA_real_
  }
  if (!is.finite(comparable) || comparable <= 0) return(NA_real_)
  return(result$concordance)
}

.omicsbag_poisson_deviance <- function(y, mu) {
  complete <- is.finite(y) & is.finite(mu) & y >= 0
  y <- y[complete]
  mu <- pmax(mu[complete], 0)
  if (!length(y)) return(0)
  contributions <- mu
  positive <- y > 0
  positive_mu <- pmax(mu[positive], 1e-10)
  contributions[positive] <- y[positive] * log(
    y[positive] / positive_mu
  ) - (y[positive] - positive_mu)
  2 * sum(contributions)
}

.multinomial_truth_index <- function(y_oob, class_names, n) {
  y <- if (is.matrix(y_oob) || is.data.frame(y_oob)) {
    y_mat <- as.matrix(y_oob)
    if (ncol(y_mat) > 1L) {
      apply(y_mat, 1L, which.max)
    } else {
      y_mat[, 1L]
    }
  } else {
    as.vector(y_oob)
  }
  if (length(y) != n) return(NULL)

  # Respect the prediction matrix column order whenever class names are
  # available.  This matters for custom learners that may return probability
  # columns in an order such as c("2", "1", "3") rather than 1..K.
  y_chr <- as.character(y)
  index <- match(y_chr, class_names)
  if (anyNA(index)) return(NULL)
  as.integer(index)
}

.omicsbag_multinomial_score <- function(y_oob, pred, y_inbag,
                                        metric = "logloss",
                                        oob_min_class = 5) {
  oob_min_class <- .validate_oob_positive_integer(
    oob_min_class, "oob_min_class"
  )
  pred <- .omicsbag_multinomial_prediction_matrix(pred)
  if (is.null(pred)) return(.oob_weight_result(0, FALSE, "invalid_prediction_matrix"))
  n <- nrow(pred)
  class_names <- colnames(pred)
  if (is.null(class_names)) class_names <- as.character(seq_len(ncol(pred)))
  truth <- .multinomial_truth_index(y_oob, class_names, n)
  if (is.null(truth) || ncol(pred) < 2L) return(.oob_weight_result(0, FALSE, "invalid_class_dimension"))
  counts <- tabulate(truth, nbins = ncol(pred))
  if (any(counts < oob_min_class)) return(.oob_weight_result(0, FALSE, "insufficient_oob_class_count"))
  inbag_n <- if (is.matrix(y_inbag) || is.data.frame(y_inbag)) {
    nrow(y_inbag)
  } else {
    length(y_inbag)
  }
  inbag_truth <- .multinomial_truth_index(y_inbag, class_names, inbag_n)
  if (is.null(inbag_truth)) return(.oob_weight_result(0, FALSE, "invalid_inbag_class"))
  inbag_counts <- tabulate(inbag_truth, nbins = ncol(pred))
  if (any(inbag_counts == 0L)) return(.oob_weight_result(0, FALSE, "missing_inbag_class"))
  prevalence <- inbag_counts / sum(inbag_counts)

  if (metric == "accuracy") {
    accuracy <- mean(max.col(pred, ties.method = "first") == truth)
    null_accuracy <- max(prevalence)
    if (null_accuracy >= 1) return(.oob_weight_result(0, FALSE, "invalid_multiclass_baseline"))
    return(.oob_weight_result(max(0, (accuracy - null_accuracy) / (1 - null_accuracy)), TRUE, "valid_score"))
  }

  one_hot <- matrix(0, nrow = n, ncol = ncol(pred))
  one_hot[cbind(seq_len(n), truth)] <- 1
  if (metric == "brier") {
    score <- mean(rowSums((one_hot - pred)^2))
    null_score <- mean(rowSums((one_hot - matrix(prevalence, n, ncol(pred), byrow = TRUE))^2))
    if (!is.finite(null_score) || null_score <= 0) return(.oob_weight_result(0, FALSE, "invalid_multiclass_baseline"))
    return(.oob_weight_result(max(0, 1 - score / null_score), TRUE, "valid_score"))
  }

  logloss <- -mean(log(pred[cbind(seq_len(n), truth)]))
  null_logloss <- -mean(log(prevalence[truth]))
  if (!is.finite(null_logloss) || null_logloss <= 0) return(.oob_weight_result(0, FALSE, "invalid_multiclass_baseline"))
  .oob_weight_result(max(0, 1 - logloss / null_logloss), TRUE, "valid_score")
}

# Calculate OOB performance weight for a single bootstrap iteration
#
# @param y_oob Vector or matrix of OOB outcomes
# @param family Character string specifying model family
#
# @return Numeric weight value (>= 0)
#
.omicsbag_oob_weight <- function(y_oob, family,
                                 y_inbag = NULL,
                                 pred,
                                 oob_score_metric = "auc",
                                 oob_multiclass_metric = "logloss",
                                 oob_min_class = 5,
                                 oob_min_event = 5) {

  supported_families <- c(
    "binomial", "gaussian", "cox", "poisson", "multinomial", "mgaussian"
  )
  oob_min_class <- .validate_oob_positive_integer(
    oob_min_class, "oob_min_class"
  )
  oob_min_event <- .validate_oob_positive_integer(
    oob_min_event, "oob_min_event"
  )
  if (!is.character(family) || length(family) != 1L ||
      !family %in% supported_families) {
    stop(sprintf("Unsupported OOB family: '%s'", paste(family, collapse = ", ")))
  }
  oob_score_metric <- match.arg(oob_score_metric, c("auc", "brier"))
  outcome_n <- function(y) {
    if (is.matrix(y) || is.data.frame(y)) nrow(y) else length(y)
  }
  classification_family <- family %in% c("binomial", "multinomial")
  valid_outcome <- function(y, expected_n = NULL) {
    if (is.null(y)) return(FALSE)
    if (!is.null(expected_n) && outcome_n(y) != expected_n) return(FALSE)
    if (classification_family) {
      values <- if (is.matrix(y) || is.data.frame(y)) as.matrix(y) else y
      return((is.numeric(values) || is.character(values) || is.factor(values)) &&
               !anyNA(values))
    }
    values <- if (is.data.frame(y)) as.matrix(y) else y
    (is.numeric(values) || is.matrix(values)) &&
      !anyNA(values) && all(is.finite(as.numeric(values)))
  }
  if (outcome_n(y_oob) < 1L || !valid_outcome(y_oob)) {
    stop(
      "y_oob must contain at least one valid non-missing OOB outcome.",
      call. = FALSE
    )
  }
  if (!is.null(y_inbag) && !valid_outcome(y_inbag)) {
    stop("y_inbag has an invalid type or missing/non-finite values",
         call. = FALSE)
  }

  # Predictions are standardized by the learner adapter before scoring. The
  # family-specific scorer revalidates dimensions/probability constraints so
  # direct internal calls cannot silently bypass the prediction contract.
  tryCatch({
    if (family %in% c("binomial", "gaussian", "cox", "poisson")) {
      numeric_pred <- suppressWarnings(as.numeric(pred))
      if (length(numeric_pred) != outcome_n(y_oob)) {
        return(.oob_weight_result(0, FALSE, "prediction_dimension_mismatch"))
      }
      if (any(!is.finite(numeric_pred))) {
        return(.oob_weight_result(0, FALSE, "nonfinite_oob_prediction"))
      }
      pred <- numeric_pred
    }

    weight <- 0

    if (family == "binomial") {
      classes <- sort(unique(as.vector(y_oob)[!is.na(y_oob)]))
      if (length(classes) != 2) {
        return(.oob_weight_result(0, FALSE, "invalid_oob_class_count"))
      }
      y_binary <- ifelse(as.vector(y_oob) == classes[2], 1, 0)
      if (sum(y_binary == 1) < oob_min_class ||
          sum(y_binary == 0) < oob_min_class) {
        return(.oob_weight_result(0, FALSE, "insufficient_oob_class_count"))
      }
      if (oob_score_metric == "brier") {
        if (is.null(y_inbag)) {
          return(.oob_weight_result(0, FALSE, "missing_inbag_outcome"))
        }
        weight <- .omicsbag_brier_skill(y_oob, pred, y_inbag)
      } else {
        # Binary classification: use AUC
        auc <- .omicsbag_auc(y_oob, pred)
        # Weight = AUC - 0.5, set to 0 if AUC < 0.5 (worse than random)
        weight <- max(0, auc - 0.5)
      }

    } else if (family == "gaussian") {
      # Regression: use predictive skill relative to the in-bag mean-only model.
      if (is.null(y_inbag)) {
        return(.oob_weight_result(0, FALSE, "missing_inbag_outcome"))
      }
      regression_skill <- .omicsbag_regression_skill(y_oob, pred, y_inbag)
      # Weight = max(0, R-squared) to ensure non-negative
      weight <- max(0, regression_skill)

    } else if (family == "cox") {
      # Survival: use C-index
      if (!is.matrix(y_oob) || ncol(y_oob) != 2L ||
          sum(y_oob[, 2L] == 1) < oob_min_event) {
        return(.oob_weight_result(0, FALSE,
                                  "insufficient_oob_survival_information"))
      }
      # pred is the linear predictor (risk score)
      cindex <- .omicsbag_cindex(y_oob[, 1], y_oob[, 2], pred)
      if (!is.finite(cindex)) {
        return(.oob_weight_result(0, FALSE,
                                  "no_comparable_survival_pairs"))
      }
      # Weight = C-index - 0.5
      weight <- max(0, cindex - 0.5)

    } else if (family == "poisson") {
      # Poisson regression: use pseudo R-squared based on deviance
      pred_response <- pred

      # Calculate deviance, including the y = 0 limit explicitly.
      dev <- .omicsbag_poisson_deviance(y_oob, pred_response)

      # Null deviance
      if (is.null(y_inbag)) {
        return(.oob_weight_result(0, FALSE, "missing_inbag_outcome"))
      }
      mean_y <- mean(as.numeric(y_inbag))
      null_dev <- .omicsbag_poisson_deviance(
        y_oob,
        rep(mean_y, length(y_oob))
      )

      # Pseudo R-squared
      pseudo_r2 <- if (is.finite(null_dev) && null_dev > 0) {
        1 - dev / null_dev
      } else {
        0
      }
      weight <- max(0, pseudo_r2)

    } else if (family == "multinomial") {
      oob_multiclass_metric <- match.arg(
        oob_multiclass_metric, c("logloss", "brier", "accuracy")
      )
      return(.omicsbag_multinomial_score(
        y_oob, pred, y_inbag, metric = oob_multiclass_metric,
        oob_min_class = oob_min_class
      ))

    } else if (family == "mgaussian") {
      # Multi-response regression: average response-level R2.
      {
        # Some engines return a singleton third dimension for multi-response
        # predictions; reduce it to samples x responses before scoring.
        pred_dims <- dim(pred)
        if (length(pred_dims) == 3L && pred_dims[3L] == 1L) {
          pred <- pred[, , 1L, drop = FALSE]
          dim(pred) <- pred_dims[1:2]
        } else {
          pred <- as.matrix(pred)
        }
        if (nrow(pred) != nrow(y_oob) && ncol(pred) == nrow(y_oob)) {
          pred <- t(pred)
        }
        if (nrow(pred) != nrow(y_oob) || ncol(pred) != ncol(y_oob)) {
          return(.oob_weight_result(0, FALSE, "prediction_dimension_mismatch"))
        }
        if (is.null(y_inbag) || !is.matrix(y_inbag) ||
            ncol(y_inbag) != ncol(y_oob)) {
          return(.oob_weight_result(0, FALSE, "inbag_dimension_mismatch"))
        }
        regression_skill_values <- numeric(ncol(y_oob))
        for (k in seq_len(ncol(y_oob))) {
          regression_skill_values[k] <- .omicsbag_regression_skill(
            y_oob[, k], pred[, k], y_inbag[, k]
          )
        }
        weight <- max(0, mean(regression_skill_values))
      }

    } else {
      stop(sprintf("Unsupported OOB family: '%s'", family))
    }

    if (!length(weight) || !is.finite(weight)) {
      return(.oob_weight_result(0, FALSE, "invalid_oob_score"))
    }
    return(.oob_weight_result(max(0, as.numeric(weight)), TRUE, "valid_score"))

  }, error = function(e) {
    warning(sprintf("OOB scoring failed for %s: %s", family, conditionMessage(e)),
            call. = FALSE)
    return(.oob_weight_result(0, FALSE, "oob_scoring_error"))
  })
}

.omicsbag_transform_oob_weights <- function(raw_weights,
                                  strategy = "raw",
                                  gamma = 0.25,
                                  valid = rep(TRUE, length(raw_weights)),
                                  bounds = c(0.75, 1.25)) {
  raw_weights <- as.numeric(raw_weights)
  raw_weights[!is.finite(raw_weights) | raw_weights < 0] <- 0
  if (!is.logical(valid) || length(valid) != length(raw_weights) || anyNA(valid)) {
    stop("valid must be a non-missing logical vector aligned to raw_weights")
  }
  strategy <- match.arg(strategy, c("raw", "shrink", "rank"))
  if (!is.numeric(bounds) || length(bounds) != 2L || any(!is.finite(bounds)) ||
      bounds[1L] <= 0 || bounds[1L] > 1 || bounds[2L] < 1 ||
      bounds[2L] < bounds[1L]) {
    stop("bounds must satisfy 0 < lower <= 1 <= upper")
  }

  if (!length(raw_weights)) return(raw_weights)
  raw_weights[!valid] <- 0
  transformed <- numeric(length(raw_weights))
  # There is deliberately no equal-vote/frequency fallback. A zero vector
  # signals that OOB aggregation is unavailable; OmicsBag() handles that
  # condition by stopping the requested OOB run.
  if (!any(valid)) return(transformed)
  valid_weights <- raw_weights[valid]
  if (sum(valid_weights) <= 0) return(transformed)
  if (strategy == "raw") return(raw_weights)

  scaled <- valid_weights / mean(valid_weights[valid_weights > 0])
  scaled[!is.finite(scaled)] <- 0

  if (strategy == "shrink") {
    # Convex combination of equal voting (1) and mean-normalized raw scores.
    if (!is.numeric(gamma) || length(gamma) != 1L ||
        !is.finite(gamma) || gamma < 0 || gamma > 1) {
      stop("gamma must be one finite number in [0, 1]")
    }
    transformed[valid] <- (1 - gamma) + gamma * scaled
    # Guard against a small number of apparently excellent OOB bags dominating
    # the feature ranking. This is intentionally conservative because OOB
    # predictive skill is not the same target as exact feature recovery.
    transformed[valid] <- pmin(pmax(transformed[valid], bounds[1L]), bounds[2L])
    positive_mean <- mean(transformed[valid])
    if (is.finite(positive_mean) && positive_mean > 0) {
      transformed[valid] <- transformed[valid] / positive_mean
      transformed[valid] <- pmin(pmax(transformed[valid], bounds[1L]), bounds[2L])
    }
    return(transformed)
  }

  if (strategy == "rank") {
    # Preserve relative ordering while removing the raw score scale.
    positive <- valid & raw_weights > 0
    if (!any(positive)) return(transformed)
    positive_weights <- raw_weights[positive]
    ranks <- rank(positive_weights, ties.method = "average")
    centered <- ranks / mean(ranks)
    transformed[positive] <- centered
    return(transformed)
  }
}
