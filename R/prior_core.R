#' Convert named support scores to bounded prior weights
#'
#' Low-level utility used by automatic network-prior builders. It converts
#' arbitrary named support scores into positive bounded feature weights. Missing
#' scores receive neutral weight one; finite scores are rank transformed, shrunk
#' toward one, normalized, and bounded. This is not a separate OmicsBag user
#' prior interface; ordinary user priors should use \code{prior_features} or
#' \code{prior_weights}.
#'
#' @param scores Named numeric vector of external scores.
#' @param feature_names Character vector defining the required output order.
#' @param strength Non-negative prior strength. Zero returns uniform weights.
#' @param lower,upper Bounds for prior weights; must contain one.
#' @param return_report Return a list with weights, aligned scores, and mapping
#'   diagnostics instead of only the weight vector.
#' @param duplicate_action How duplicated score names are handled. The default
#'   \code{"error"} prevents accidental aggregation; \code{"mean"} and
#'   \code{"max"} aggregate finite values and emit a warning.
#'
#' @return A named numeric vector, or a diagnostic list when
#'   \code{return_report = TRUE}.
#' @export
bounded_prior_weights <- function(scores,
                                  feature_names = names(scores),
                                  strength = 0.5,
                                  lower = 0.5,
                                  upper = 2,
                                  return_report = FALSE,
                                  duplicate_action = c("error", "mean", "max")) {
  duplicate_action <- match.arg(duplicate_action)
  if (!is.numeric(scores) || is.null(names(scores))) {
    stop("scores must be a named numeric vector.")
  }
  if (any(is.na(names(scores))) || any(names(scores) == "")) {
    stop("scores must have non-empty names.")
  }
  if (any(is.infinite(scores))) {
    stop("scores may contain NA for missing evidence, but not Inf or -Inf.")
  }
  duplicate_names <- unique(names(scores)[duplicated(names(scores))])
  if (length(duplicate_names)) {
    if (duplicate_action == "error") {
      stop(
        "Duplicated score names detected: ",
        paste(utils::head(duplicate_names, 10L), collapse = ", "),
        if (length(duplicate_names) > 10L) " ..." else "",
        ". Set duplicate_action to 'mean' or 'max' to aggregate explicitly."
      )
    }
    warning(
      "Aggregating duplicated score names using duplicate_action = '",
      duplicate_action, "'."
    )
    aggregate_score <- function(x) {
      finite <- x[is.finite(x)]
      if (!length(finite)) return(NA_real_)
      if (duplicate_action == "mean") mean(finite) else max(finite)
    }
    scores <- vapply(split(scores, names(scores)), aggregate_score, numeric(1))
  }
  if (!is.character(feature_names) || !length(feature_names) ||
      any(is.na(feature_names)) || any(feature_names == "") ||
      anyDuplicated(feature_names)) {
    stop("feature_names must contain unique, non-empty names.")
  }
  scalar_ok <- function(x) {
    is.numeric(x) && length(x) == 1L && is.finite(x)
  }
  if (!scalar_ok(strength) || strength < 0 || strength > 20) {
    stop("strength must be one finite number between zero and 20.")
  }
  if (!scalar_ok(lower) || !scalar_ok(upper) || lower <= 0 ||
      lower >= 1 || upper <= 1 || lower >= upper) {
    stop("lower and upper must satisfy 0 < lower < 1 < upper.")
  }

  aligned <- stats::setNames(rep(NA_real_, length(feature_names)), feature_names)
  overlap <- intersect(feature_names, names(scores))
  aligned[overlap] <- scores[overlap]
  mapped <- is.finite(aligned)
  weights <- stats::setNames(rep(1, length(feature_names)), feature_names)

  if (strength > 0 && any(mapped)) {
    values <- aligned[mapped]
    if (length(values) == 1L || length(unique(values)) == 1L) {
      transformed <- rep(0, length(values))
    } else {
      transformed <- 2 * (rank(values, ties.method = "average") - 1) /
        (length(values) - 1) - 1
    }
    raw_weights <- exp(strength * transformed)
    objective <- function(log_scale) {
      mean(pmin(pmax(exp(log_scale) * raw_weights, lower), upper)) - 1
    }
    scale_log <- stats::uniroot(objective, c(-30, 30))$root
    weights[mapped] <- pmin(
      pmax(exp(scale_log) * raw_weights, lower), upper
    )
  }

  report <- data.frame(
    features = length(feature_names), mapped = sum(mapped),
    unmapped = sum(!mapped), coverage = mean(mapped), strength = strength,
    lower = lower, upper = upper,
    duplicated_names = length(duplicate_names),
    duplicate_action = duplicate_action,
    supplied_feature_names = length(overlap),
    absent_feature_names = length(feature_names) - length(overlap),
    nonfinite_supplied_scores = sum(!is.finite(aligned[overlap])),
    neutral_weights = sum(abs(weights - 1) < sqrt(.Machine$double.eps)),
    lower_bound_hits = sum(abs(weights - lower) < sqrt(.Machine$double.eps)),
    upper_bound_hits = sum(abs(weights - upper) < sqrt(.Machine$double.eps)),
    score_min = if (any(mapped)) min(aligned[mapped]) else NA_real_,
    score_max = if (any(mapped)) max(aligned[mapped]) else NA_real_,
    weight_min = min(weights), weight_max = max(weights),
    stringsAsFactors = FALSE
  )
  if (return_report) {
    return(list(weights = weights, scores = aligned, report = report))
  }
  attr(weights, "prior_report") <- report
  weights
}

.center_bounded_prior <- function(values, lower, upper) {
  if (!length(values)) return(values)
  if (!is.numeric(values) || any(!is.finite(values)) || any(values <= 0)) {
    stop("values must contain finite strictly positive numbers.")
  }
  if (length(unique(values)) == 1L) {
    out <- rep(1, length(values))
    names(out) <- names(values)
    return(out)
  }
  log_values <- log(values)
  log_lower <- log(lower)
  log_upper <- log(upper)
  objective <- function(log_scale) {
    bounded_log <- pmin(pmax(log_values + log_scale, log_lower), log_upper)
    mean(exp(bounded_log)) - 1
  }
  # These data-adaptive endpoints force all scaled values below/above the
  # requested bounds without overflowing for extremely large/small priors.
  interval <- c(
    log_lower - max(log_values) - 1,
    log_upper - min(log_values) + 1
  )
  scale_log <- stats::uniroot(objective, interval, tol = 1e-12)$root
  out <- exp(pmin(pmax(log_values + scale_log, log_lower), log_upper))
  names(out) <- names(values)
  out
}
#' Combine positive prior-weight vectors
#'
#' Aligns named prior vectors and combines them on the geometric/log scale,
#' where prior weight one remains neutral. The result can optionally be
#' normalized to mean one.
#'
#' @param ... Two or more positive numeric prior vectors.
#' @param weights Optional non-negative source-combination weights.
#' @param normalize Whether to normalize the combined vector to mean one.
#' @param rebound Whether to re-center and bound the combined prior after
#'   combination.
#' @param final_lower,final_upper Strict bounds used when \code{rebound=TRUE};
#'   they must satisfy \code{0 < final_lower < 1 < final_upper}.
#' @return A positive numeric prior vector.
#' @export
combine_prior_weights <- function(..., weights = NULL, normalize = FALSE,
                                  rebound = FALSE, final_lower = 0.5,
                                  final_upper = 2) {
  if (!is.logical(rebound) || length(rebound) != 1L || is.na(rebound)) {
    stop("rebound must be TRUE or FALSE.")
  }
  if (!is.numeric(final_lower) || length(final_lower) != 1L ||
      !is.finite(final_lower) || !is.numeric(final_upper) ||
      length(final_upper) != 1L || !is.finite(final_upper) ||
      final_lower <= 0 || final_lower >= 1 || final_upper <= 1 ||
      final_lower >= final_upper) {
    stop("final_lower and final_upper must satisfy 0 < lower < 1 < upper.")
  }
  prior_list <- list(...)
  if (length(prior_list) < 2L) stop("Provide at least two prior vectors.")
  valid <- vapply(prior_list, function(x) {
    is.numeric(x) && length(x) > 0L && all(is.finite(x)) && all(x > 0)
  }, logical(1))
  if (!all(valid)) stop("All prior vectors must contain finite positive values.")
  if (length(unique(vapply(prior_list, length, integer(1)))) != 1L) {
    stop("All prior vectors must have the same length.")
  }
  first_names <- names(prior_list[[1]])
  named <- vapply(prior_list, function(x) !is.null(names(x)), logical(1))
  if (any(named) && !all(named)) stop("Prior vectors must all be named or all unnamed.")
  if (all(named)) {
    if (anyNA(first_names) || any(first_names == "") || anyDuplicated(first_names)) {
      stop("Prior names must be unique and non-empty.")
    }
    for (i in seq_along(prior_list)) {
      if (anyDuplicated(names(prior_list[[i]])) ||
          !setequal(names(prior_list[[i]]), first_names)) {
        stop("Prior vector ", i, " has incompatible names.")
      }
      prior_list[[i]] <- prior_list[[i]][first_names]
    }
  }
  if (is.null(weights)) weights <- rep(1, length(prior_list))
  if (!is.numeric(weights) || length(weights) != length(prior_list) ||
      any(!is.finite(weights)) || any(weights < 0) || sum(weights) <= 0) {
    stop("weights must be finite, non-negative, match the priors, and have positive sum.")
  }
  weights <- weights / sum(weights)
  combined <- exp(Reduce("+", Map(
    function(x, w) log(x) * w, prior_list, weights
  )))
  if (rebound) {
    # Re-centering is scale invariant, so a separate pre-normalization would be redundant.
    combined <- .center_bounded_prior(combined, final_lower, final_upper)
  } else if (normalize) {
    combined <- combined / mean(combined)
  }
  combined
}

#' Convert prior support weights to learner feature-penalty factors
#'
#' Larger prior support maps to a smaller penalty through an exact inverse.
#' The reference glmnet learner forwards these values as \code{penalty.factor};
#' custom learners declaring \code{feature_prior=TRUE} must honor the same
#' non-negative feature-penalty semantics.
#'
#' @param prior_weights Finite, strictly positive prior support weights.
#' @param normalize Whether to normalize penalty factors to mean one.
#' @return Positive penalty factors aligned to the input.
#' @export
prior_to_penalty <- function(prior_weights, normalize = TRUE) {
  if (!is.numeric(prior_weights) || !length(prior_weights) ||
      any(!is.finite(prior_weights)) || any(prior_weights <= 0)) {
    stop("prior_weights must contain finite strictly positive values.")
  }
  penalty <- 1 / prior_weights
  if (normalize) penalty <- penalty / mean(penalty)
  names(penalty) <- names(prior_weights)
  penalty
}

#' Summarize prior coverage and weight behavior
#'
#' @param prior_weights Named positive prior vector.
#' @param groups Optional grouping vector used for group-level summaries.
#' @return A list containing a one-row summary and optional group summary.
#' @examples
#' prior_diagnostics(c(A = 0.8, B = 1, C = 1.4))
#' @export
prior_diagnostics <- function(prior_weights, groups = NULL) {
  if (!is.numeric(prior_weights) || is.null(names(prior_weights)) ||
      any(!is.finite(prior_weights)) || any(prior_weights <= 0)) {
    stop("prior_weights must be a named finite strictly positive vector.")
  }
  tolerance <- sqrt(.Machine$double.eps)
  non_neutral <- abs(prior_weights - 1) > tolerance
  summary <- data.frame(
    features = length(prior_weights), non_neutral = sum(non_neutral),
    neutral = sum(!non_neutral), non_neutral_fraction = mean(non_neutral),
    min = min(prior_weights), max = max(prior_weights),
    mean = mean(prior_weights), sd = stats::sd(prior_weights),
    stringsAsFactors = FALSE
  )
  group_summary <- NULL
  if (!is.null(groups)) {
    if (!is.character(groups) && !is.factor(groups)) stop("groups must be a character or factor vector.")
    aligned <- groups
    if (!is.null(names(groups))) {
      if (anyNA(names(groups)) || any(names(groups) == "") || anyDuplicated(names(groups)) ||
          !setequal(names(prior_weights), names(groups))) {
        stop("Named groups must uniquely and exactly match prior_weights.")
      }
      aligned <- groups[names(prior_weights)]
    }
    if (length(aligned) != length(prior_weights)) {
      stop("groups must match prior_weights length or be named by feature.")
    }
    if (anyNA(aligned) || any(as.character(aligned) == "")) stop("groups must not contain missing or empty labels.")
    group_summary <- do.call(rbind, lapply(unique(as.character(aligned)),
      function(group) {
        x <- prior_weights[as.character(aligned) == group]
        data.frame(group = group, features = length(x), mean = mean(x),
                   sd = stats::sd(x), min = min(x), max = max(x),
                   stringsAsFactors = FALSE)
      }))
  }
  list(summary = summary, group_summary = group_summary,
       histogram = graphics::hist(prior_weights, plot = FALSE))
}

#' Compare two prior vectors
#'
#' @param prior1,prior2 Named positive prior vectors.
#' @return Correlation, overlap, and aligned feature-level comparison.
#' @examples
#' compare_prior(c(A = 1, B = 1.5), c(A = 0.8, B = 1.2))
#' @export
compare_prior <- function(prior1, prior2) {
  if (!is.numeric(prior1) || !is.numeric(prior2) ||
      is.null(names(prior1)) || is.null(names(prior2)) ||
      any(!is.finite(prior1)) || any(!is.finite(prior2)) ||
      any(prior1 <= 0) || any(prior2 <= 0) || anyNA(names(prior1)) ||
      anyNA(names(prior2)) || any(names(prior1) == "") ||
      any(names(prior2) == "") || anyDuplicated(names(prior1)) ||
      anyDuplicated(names(prior2))) {
    stop("Both priors must be named, unique, finite strictly positive vectors.")
  }
  common <- intersect(names(prior1), names(prior2))
  if (!length(common)) stop("The priors have no common features.")
  x <- prior1[common]; y <- prior2[common]
  list(
    n_common = length(common), overlap_fraction = length(common) /
      length(union(names(prior1), names(prior2))),
    correlation = if (length(common) > 1L) stats::cor(x, y) else NA_real_,
    spearman = if (length(common) > 1L) stats::cor(x, y, method = "spearman") else NA_real_,
    aligned = data.frame(feature = common, prior1 = unname(x), prior2 = unname(y),
                         stringsAsFactors = FALSE)
  )
}


.omicsbag_user_feature_prior <- function(feature_names, prior_features,
                                         prior_feature_weight = 1.25,
                                         lower = 0.5, upper = 2) {
  if (!is.character(feature_names) || !length(feature_names) ||
      anyNA(feature_names) || any(!nzchar(feature_names)) ||
      anyDuplicated(feature_names)) {
    stop("feature_names must contain unique non-empty identifiers.", call. = FALSE)
  }
  if (!is.character(prior_features) || !length(prior_features) ||
      anyNA(prior_features) || any(!nzchar(prior_features))) {
    stop("prior_features must be a non-empty character vector.", call. = FALSE)
  }
  prior_features <- unique(prior_features)
  if (!is.numeric(prior_feature_weight) || length(prior_feature_weight) != 1L ||
      !is.finite(prior_feature_weight) || prior_feature_weight < 1 ||
      prior_feature_weight > 2) {
    stop("prior_feature_weight must be one finite number in [1, 2].",
         call. = FALSE)
  }
  if (!is.numeric(lower) || length(lower) != 1L || !is.finite(lower) ||
      !is.numeric(upper) || length(upper) != 1L || !is.finite(upper) ||
      lower <= 0 || lower >= 1 || upper <= 1 || lower >= upper) {
    stop("lower and upper must satisfy 0 < lower < 1 < upper.", call. = FALSE)
  }

  feature_suffix <- sub("^.*::", "", feature_names)
  matched_by_entry <- lapply(prior_features, function(id) {
    feature_names[feature_names == id | feature_suffix == id]
  })
  names(matched_by_entry) <- prior_features
  unmatched <- names(matched_by_entry)[lengths(matched_by_entry) == 0L]
  if (length(unmatched)) {
    stop(
      "prior_features contains identifiers that do not map to any model feature: ",
      paste(utils::head(unmatched, 20L), collapse = ", "),
      if (length(unmatched) > 20L) " ..." else "",
      call. = FALSE
    )
  }

  matched_features <- unique(unlist(matched_by_entry, use.names = FALSE))
  weights <- stats::setNames(rep(1, length(feature_names)), feature_names)
  weights[matched_features] <- prior_feature_weight
  weights <- pmin(pmax(weights, lower), upper)
  names(weights) <- feature_names
  list(
    weights = weights,
    matched_features = matched_features,
    matched_by_entry = matched_by_entry
  )
}
