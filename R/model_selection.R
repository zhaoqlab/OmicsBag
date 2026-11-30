.make_omicsbag_foldid <- function(y, family, nfolds, seed, groups = NULL) {
  n <- if (is.matrix(y) || is.data.frame(y) || inherits(y, "Surv")) {
    nrow(y)
  } else {
    length(y)
  }
  nfolds <- .validate_omicsbag_integer(nfolds, "nfolds", minimum = 3L)
  if (n < 3L) stop("At least three observations are required for CV")
  foldid <- integer(n)
  if (!is.null(seed)) {
    old_seed <- if (exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)) {
      get(".Random.seed", envir = .GlobalEnv, inherits = FALSE)
    } else NULL
    set.seed(as.integer(seed))
    on.exit({
      if (is.null(old_seed)) {
        if (exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)) {
          rm(".Random.seed", envir = .GlobalEnv)
        }
      } else {
        assign(".Random.seed", old_seed, envir = .GlobalEnv)
      }
    }, add = TRUE)
  }

  outcome_strata <- NULL
  if (family %in% c("binomial", "multinomial")) {
    outcome_strata <- if (is.matrix(y)) y[, 1L] else y
  } else if (family == "cox" && is.matrix(y) && ncol(y) >= 2L) {
    outcome_strata <- y[, 2L]
  }

  if (!is.null(groups)) {
    if (length(groups) != n || anyNA(groups)) {
      stop("groups must have one non-missing value per observation")
    }
    groups <- as.character(groups)
    group_levels <- unique(groups)
    group_indices <- split(seq_len(n), factor(groups, levels = group_levels))
    group_strata <- NULL
    if (!is.null(outcome_strata)) {
      mixed <- vapply(
        group_indices,
        function(index) length(unique(outcome_strata[index])) > 1L,
        logical(1)
      )
      if (any(mixed)) {
        warning(
          "Some cv_group units contain mixed outcome strata; majority strata are used for fold balancing",
          call. = FALSE
        )
      }
      group_strata <- vapply(group_indices, function(index) {
        values <- as.character(outcome_strata[index])
        tab <- sort(table(values), decreasing = TRUE)
        names(tab)[1L]
      }, character(1))
    }
    max_folds <- length(group_indices)
    if (!is.null(group_strata) && length(unique(group_strata)) > 1L) {
      max_folds <- min(max_folds, min(table(group_strata)))
    }
    if (max_folds < 3L) {
      stop(
        "Fewer than three independent groups per required outcome stratum are available for CV",
        call. = FALSE
      )
    }
    effective_folds <- min(nfolds, max_folds)
    if (effective_folds < nfolds) {
      warning(
        "Reducing nfolds from ", nfolds, " to ", effective_folds,
        " to respect independent groups and outcome strata", call. = FALSE
      )
    }
    assign_group_folds <- function(group_ids) {
      # Greedy largest-group-first assignment balances observation counts while
      # keeping every group intact.  Stratified calls below apply the same
      # rule within each outcome stratum.
      ordered <- group_ids[order(
        vapply(group_indices[group_ids], length, integer(1)),
        decreasing = TRUE
      )]
      loads <- numeric(effective_folds)
      assigned <- integer(length(group_indices))
      for (gid in ordered) {
        candidates <- which(loads == min(loads))
        fold <- candidates[sample.int(length(candidates), 1L)]
        assigned[gid] <- fold
        loads[fold] <- loads[fold] + length(group_indices[[gid]])
      }
      assigned
    }
    if (is.null(group_strata)) {
      group_fold <- assign_group_folds(seq_along(group_indices))
    } else {
      # Every group belongs to exactly one majority stratum, so the per-stratum
      # assignments never overlap and can be written directly by group.
      group_fold <- integer(length(group_indices))
      for (level in unique(group_strata)) {
        group_ids <- which(group_strata == level)
        group_fold[group_ids] <- assign_group_folds(group_ids)[group_ids]
      }
    }
    for (i in seq_along(group_indices)) foldid[group_indices[[i]]] <- group_fold[i]
    return(foldid)
  }

  max_folds <- n
  if (!is.null(outcome_strata) && length(unique(outcome_strata)) > 1L) {
    max_folds <- min(max_folds, min(table(outcome_strata)))
  }
  if (max_folds < 3L) {
    stop(
      "Fewer than three observations per required outcome stratum are available for CV",
      call. = FALSE
    )
  }
  effective_folds <- min(nfolds, max_folds)
  if (effective_folds < nfolds) {
    warning(
      "Reducing nfolds from ", nfolds, " to ", effective_folds,
      " to preserve outcome stratification", call. = FALSE
    )
  }

  if (is.null(outcome_strata)) {
    foldid[sample.int(n)] <- rep(seq_len(effective_folds), length.out = n)
  } else {
    for (level in unique(outcome_strata)) {
      index <- which(outcome_strata == level)
      index <- index[sample.int(length(index))]
      foldid[index] <- rep(seq_len(effective_folds), length.out = length(index))
    }
  }
  foldid
}

# Validate, normalize and retain a user-supplied sample-level fold assignment.
# Bootstrap fits duplicate observations, so OmicsBag later maps these labels to
# each bootstrap bag rather than inventing a new random partition.
.validate_omicsbag_foldid <- function(foldid, n, nfolds = NULL,
                                      name = "foldid") {
  if (is.null(foldid)) return(NULL)
  if (!is.numeric(foldid) || length(foldid) != n || any(!is.finite(foldid)) ||
      any(foldid != as.integer(foldid)) || any(foldid < 1L)) {
    stop(name, " must contain one positive integer fold label per sample.",
         call. = FALSE)
  }
  foldid <- as.integer(foldid)
  foldid <- match(foldid, sort(unique(foldid)))
  if (length(unique(foldid)) < 3L) {
    stop(name, " must define at least three folds.", call. = FALSE)
  }
  if (!is.null(nfolds) && length(unique(foldid)) > nfolds) {
    warning(name, " defines ", length(unique(foldid)),
            " folds; nfolds is recorded but the supplied assignment is used.",
            call. = FALSE)
  }
  foldid
}

# A supplied fold assignment must keep every cv_group unit in one fold.
# This check is intentionally separate from fold-label validation because
# named cv_group values are aligned to the assay sample order by OmicsBag().
.validate_omicsbag_group_foldid <- function(cv_group, foldid) {
  if (is.null(cv_group) || is.null(foldid)) return(invisible(NULL))
  if (length(cv_group) != length(foldid) || anyNA(cv_group)) {
    stop("cv_group must contain one non-missing value per foldid entry.",
         call. = FALSE)
  }
  groups <- as.character(cv_group)
  by_group <- split(as.integer(foldid), groups, drop = TRUE)
  conflicting <- names(by_group)[vapply(by_group, function(x) {
    length(unique(x)) > 1L
  }, logical(1))]
  if (length(conflicting)) {
    stop(
      "Each cv_group must map to one fold when foldid is supplied; conflicting ",
      "folds for group(s): ", paste(utils::head(conflicting, 10L), collapse = ", "),
      if (length(conflicting) > 10L) " ..." else "", ".", call. = FALSE
    )
  }
  invisible(NULL)
}

.rank_omicsbag_cvfit <- function(fit, lambda_type, top_k, penalty_factor = NULL) {
  coefficient <- stats::coef(fit, s = lambda_type)
  if (is.list(coefficient)) {
    stop("stability.1se currently supports one-response models only")
  }
  chosen <- as.numeric(coefficient)[-1]
  names(chosen) <- rownames(coefficient)[-1]
  path <- as.matrix(fit$glmnet.fit$beta)
  feature_names <- rownames(path)
  chosen_abs <- abs(chosen[feature_names])
  entered <- path != 0
  entry_index <- apply(entered, 1, function(row) {
    match(TRUE, row, nomatch = NA_integer_)
  })
  entry_lambda <- rep(-Inf, length(feature_names))
  has_entry <- !is.na(entry_index)
  entry_lambda[has_entry] <- fit$glmnet.fit$lambda[entry_index[has_entry]]
  path_max_abs <- apply(abs(path), 1, max)
  if (!is.null(penalty_factor)) {
    penalty_names <- names(penalty_factor)
    if (is.null(penalty_names)) {
      if (length(penalty_factor) != length(feature_names)) {
        stop("Unnamed penalty_factor must match the number of model features.")
      }
      penalty_names <- feature_names
    } else {
      if (length(penalty_names) != length(penalty_factor) ||
          anyNA(penalty_names) || any(!nzchar(penalty_names)) ||
          anyDuplicated(penalty_names)) {
        stop("Named penalty_factor must have unique non-empty names.")
      }
      if (!all(feature_names %in% penalty_names)) {
        stop("Named penalty_factor must cover all model features.")
      }
    }
    penalty_factor <- as.numeric(penalty_factor)
    names(penalty_factor) <- penalty_names
    candidate_features <- intersect(feature_names,
                                    names(penalty_factor)[penalty_factor > 0])
    feature_names <- candidate_features
  }
  if (!length(feature_names)) return(character())
  chosen_abs <- chosen_abs[feature_names]
  entry_lambda <- entry_lambda[feature_names]
  path_max_abs <- path_max_abs[feature_names]
  selected <- chosen[feature_names] != 0
  ordering <- order(
    -as.integer(selected),
    -chosen_abs,
    -entry_lambda,
    -path_max_abs,
    feature_names
  )
  utils::head(feature_names[ordering], min(top_k, length(feature_names)))
}

.mean_omicsbag_jaccard <- function(feature_sets) {
  if (length(feature_sets) < 2L) return(NA_real_)
  pairs <- utils::combn(seq_along(feature_sets), 2)
  mean(apply(pairs, 2, function(index) {
    left <- feature_sets[[index[1]]]
    right <- feature_sets[[index[2]]]
    union_size <- length(union(left, right))
    if (!union_size) 1 else length(intersect(left, right)) / union_size
  }))
}

.score_omicsbag_alpha_stability <- function(
    x,
    response,
    family,
    candidate_alphas,
    penalty_factor,
    seed,
    boot_n,
    top_k,
    lambda_type,
    source_foldid,
    cox_ties = NULL) {
  lambda_type <- match.arg(lambda_type, c("lambda.1se", "lambda.min"))
  if (!is.null(seed)) {
    old_seed <- if (exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)) {
      get(".Random.seed", envir = .GlobalEnv, inherits = FALSE)
    } else NULL
    set.seed(as.integer(seed))
    on.exit({
      if (is.null(old_seed)) {
        if (exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)) {
          rm(".Random.seed", envir = .GlobalEnv)
        }
      } else {
        assign(".Random.seed", old_seed, envir = .GlobalEnv)
      }
    }, add = TRUE)
  }
  if (length(source_foldid) != nrow(x) || anyNA(source_foldid) ||
      length(unique(source_foldid)) < 3L) {
    stop("source_foldid must define at least three folds for every row of x")
  }
  sample_indices <- replicate(
    boot_n,
    sample.int(nrow(x), nrow(x), replace = TRUE),
    simplify = FALSE
  )
  feature_sets <- stats::setNames(
    lapply(candidate_alphas, function(x) vector("list", length(sample_indices))),
    as.character(candidate_alphas)
  )
  fit_valid <- matrix(
    FALSE,
    nrow = length(sample_indices),
    ncol = length(candidate_alphas),
    dimnames = list(NULL, as.character(candidate_alphas))
  )
  panel_valid <- fit_valid
  for (bootstrap_id in seq_along(sample_indices)) {
    index <- sample_indices[[bootstrap_id]]
    bootstrap_y <- response[index]
    if (family == "binomial" && length(unique(bootstrap_y)) < 2L) next
    # Bootstrap duplicates inherit the fold of their source observation.
    # This prevents the same patient/observation from crossing CV folds even
    # when the caller did not provide an explicit grouping vector.
    foldid <- source_foldid[index]
    if (length(unique(foldid)) < 3L) next
    for (candidate_alpha in candidate_alphas) {
      arguments <- list(
        x = x[index, , drop = FALSE],
        y = bootstrap_y,
        family = family,
        alpha = candidate_alpha,
        foldid = foldid
      )
      if (!is.null(penalty_factor)) {
        arguments$penalty.factor <- penalty_factor
      }
      fit <- tryCatch(
        do.call(.fit_cv_glmnet, c(arguments, list(cox.ties = cox_ties))),
        error = function(error) NULL
      )
      if (is.null(fit)) next
      fit_valid[bootstrap_id, as.character(candidate_alpha)] <- TRUE
      panel <- tryCatch(
          .rank_omicsbag_cvfit(fit, lambda_type, top_k, penalty_factor),
        error = function(error) character()
      )
      if (length(panel)) {
        key <- as.character(candidate_alpha)
        panel_valid[bootstrap_id, key] <- TRUE
        feature_sets[[key]][[bootstrap_id]] <- panel
      }
    }
  }
  # Jaccard is defined only on paired bootstrap replicates for which every
  # candidate produced a valid panel. Fit validity remains a separate
  # diagnostic and must not turn a failed panel extraction into an empty set.
  common_valid <- which(rowSums(panel_valid) == ncol(panel_valid))
  do.call(rbind, lapply(names(feature_sets), function(key) {
    sets <- feature_sets[[key]][common_valid]
    candidate_index <- match(key, colnames(fit_valid))
    data.frame(
      alpha = as.numeric(key),
      stability = .mean_omicsbag_jaccard(sets),
      stability_fit_valid_bootstraps = sum(fit_valid[, candidate_index]),
      stability_fit_valid_rate = mean(fit_valid[, candidate_index]),
      stability_panel_valid_bootstraps = sum(panel_valid[, candidate_index]),
      stability_panel_valid_rate = mean(panel_valid[, candidate_index]),
      stability_common_valid_bootstraps = length(common_valid),
       stability_common_valid_rate = mean(rowSums(panel_valid) == ncol(panel_valid)),
      stability_metric = "top_k_jaccard_ranking",
      stringsAsFactors = FALSE
    )
  }))
}

.tune_omicsbag_alpha <- function(
    x,
    y,
    family,
    alpha_grid,
    alpha_selection,
    nfolds,
    penalty_factor,
    seed,
    stability_boot_n = 30L,
    stability_top_k = 20L,
    stability_min_valid_rate = 0.8,
    lambda_type = "lambda.min",
    groups = NULL,
    foldid = NULL,
    cox_ties = NULL) {
  lambda_type <- match.arg(lambda_type, c("lambda.1se", "lambda.min"))
  alpha_grid <- sort(unique(as.numeric(alpha_grid)))
  if (!length(alpha_grid) || any(!is.finite(alpha_grid)) ||
      any(alpha_grid <= 0 | alpha_grid > 1)) {
    stop("alpha_grid must contain finite values in (0, 1] for sparse feature selection")
  }
  alpha_selection <- match.arg(
    alpha_selection,
    c("cv.1se", "cv.min", "stability.1se")
  )
  if (alpha_selection == "stability.1se" && family != "binomial") {
    stop("stability.1se currently supports family='binomial' only")
  }
  available_ranked_features <- if (is.null(penalty_factor)) {
    ncol(x)
  } else {
    sum(as.numeric(penalty_factor) > 0)
  }
  stability_top_k_effective <- min(as.integer(stability_top_k),
                                   as.integer(available_ranked_features))
  if (identical(alpha_selection, "stability.1se") &&
      stability_top_k_effective < stability_top_k) {
    warning(
      "alpha_stability_top_k exceeds the number of rankable features; using ",
      stability_top_k_effective, " feature(s).", call. = FALSE
    )
  }
  if (is.null(foldid)) {
    foldid <- .make_omicsbag_foldid(y, family, nfolds, seed, groups = groups)
  } else if (length(foldid) != nrow(x) || anyNA(foldid) ||
             length(unique(foldid)) < 3L) {
    stop("foldid must define at least three non-missing folds for every row of x")
  }
  response <- if (is.matrix(y) && ncol(y) == 1L) y[, 1] else y

  tuning_rows <- lapply(alpha_grid, function(candidate_alpha) {
    arguments <- list(
      x = x,
      y = response,
      family = family,
      alpha = candidate_alpha,
      foldid = foldid
    )
    if (!is.null(penalty_factor)) {
      arguments$penalty.factor <- penalty_factor
    }
    fit <- tryCatch(
      do.call(.fit_cv_glmnet, c(arguments, list(cox.ties = cox_ties))),
      error = function(error) error
    )
    if (inherits(fit, "error")) {
      return(data.frame(
        alpha = candidate_alpha,
        cv_error = NA_real_,
        cv_se = NA_real_,
        lambda = NA_real_,
        lambda_type = lambda_type,
        error = conditionMessage(fit),
        stringsAsFactors = FALSE
      ))
    }
    target_lambda <- if (lambda_type == "lambda.1se") {
      fit$lambda.1se
    } else {
      fit$lambda.min
    }
    best_index <- which.min(abs(log(fit$lambda) - log(target_lambda)))
    data.frame(
      alpha = candidate_alpha,
      cv_error = fit$cvm[best_index],
      cv_se = fit$cvsd[best_index],
      lambda = fit$lambda[best_index],
      lambda_type = lambda_type,
      error = NA_character_,
      stringsAsFactors = FALSE
    )
  })
  tuning <- do.call(rbind, tuning_rows)
  valid <- which(is.finite(tuning$cv_error))
  if (!length(valid)) {
    stop(
      "alpha tuning failed for every candidate: ",
      paste(unique(stats::na.omit(tuning$error)), collapse = "; ")
    )
  }

  # Alpha-level CV-1SE rule. This is separate from glmnet's lambda.1se:
  # lambda_type determines the operating point within each alpha, whereas
  # this threshold compares CV errors across candidate alpha values.
  best_index <- valid[which.min(tuning$cv_error[valid])]
  threshold <- tuning$cv_error[best_index] + tuning$cv_se[best_index]
  eligible <- valid[tuning$cv_error[valid] <= threshold]
  tuning$eligible_1se <- seq_len(nrow(tuning)) %in% eligible
  tuning$stability <- NA_real_
  tuning$stability_fit_valid_bootstraps <- NA_integer_
  tuning$stability_fit_valid_rate <- NA_real_
  tuning$stability_panel_valid_bootstraps <- NA_integer_
  tuning$stability_panel_valid_rate <- NA_real_
  tuning$stability_common_valid_bootstraps <- NA_integer_
  tuning$stability_common_valid_rate <- NA_real_
  tuning$stability_metric <- NA_character_
  if (alpha_selection == "cv.min") {
    selected_index <- best_index
  } else if (alpha_selection == "cv.1se") {
    selected_index <- eligible[which.max(tuning$alpha[eligible])]
  } else {
    # stability.1se means CV-1SE-constrained stability selection: eligible
    # alpha values are defined above, then Top-K stability chooses among them.
    stability <- .score_omicsbag_alpha_stability(
      x = x,
      response = response,
      family = family,
      candidate_alphas = tuning$alpha[eligible],
      penalty_factor = penalty_factor,
      seed = seed,
      boot_n = stability_boot_n,
      top_k = stability_top_k_effective,
      lambda_type = lambda_type,
      source_foldid = foldid,
      cox_ties = cox_ties
    )
    matched <- match(tuning$alpha, stability$alpha)
    tuning$stability <- stability$stability[matched]
    tuning$stability_fit_valid_bootstraps <-
      stability$stability_fit_valid_bootstraps[matched]
    tuning$stability_fit_valid_rate <- stability$stability_fit_valid_rate[matched]
    tuning$stability_panel_valid_bootstraps <-
      stability$stability_panel_valid_bootstraps[matched]
    tuning$stability_panel_valid_rate <-
      stability$stability_panel_valid_rate[matched]
    tuning$stability_common_valid_bootstraps <-
      stability$stability_common_valid_bootstraps[matched]
    tuning$stability_common_valid_rate <-
      stability$stability_common_valid_rate[matched]
    tuning$stability_metric <- stability$stability_metric[matched]
    common_valid_reliable <- length(stability$stability_common_valid_rate) &&
      is.finite(stability$stability_common_valid_rate[1L]) &&
      stability$stability_common_valid_rate[1L] >= stability_min_valid_rate
    if (!common_valid_reliable) {
      warning(
        sprintf(
          "Only %.1f%% of stability bootstraps were common-valid across candidate alphas; " ,
          100 * stability$stability_common_valid_rate[1L]
        ),
        " Top-K ranking stability should be interpreted as low reliability."
      )
    }
    stable <- eligible[
      is.finite(tuning$stability[eligible]) &
        tuning$stability_panel_valid_rate[eligible] >= stability_min_valid_rate &
        common_valid_reliable
    ]
    if (!length(stable)) {
      warning(
        "stability.1se could not score any eligible alpha; ",
        "falling back to cv.1se."
      )
      selected_index <- eligible[which.max(tuning$alpha[eligible])]
    } else {
      best_stability <- max(tuning$stability[stable])
      tied <- stable[
        abs(tuning$stability[stable] - best_stability) <=
          sqrt(.Machine$double.eps)
      ]
      selected_index <- tied[which.max(tuning$alpha[tied])]
    }
  }
  tuning$selected <- seq_len(nrow(tuning)) == selected_index
  tuning$stability_top_k_requested <- if (alpha_selection == "stability.1se") {
    as.integer(stability_top_k)
  } else NA_integer_
  tuning$stability_top_k_effective <- if (alpha_selection == "stability.1se") {
    as.integer(stability_top_k_effective)
  } else NA_integer_
  tuning$stability_rank_tie_policy <- if (alpha_selection == "stability.1se") {
    "selected_then_abs_coefficient_then_entry_lambda_then_path_max_then_feature_name"
  } else NA_character_

  list(
    alpha = tuning$alpha[selected_index],
    tuning = tuning,
    foldid = foldid,
    selection = alpha_selection
  )
}

#' Extract the feature panel selected by an OmicsBag cutoff
#'
#' Converts the result table returned by \code{\link{OmicsBag}} into the
#' feature panel selected by PST or CEP. This is useful when ranking-based and
#' native-cutoff evaluations need to be reported separately.
#'
#' @param object An OmicsBag result list or its \code{results} data frame.
#' @param method Cutoff method: \code{"auto"}, \code{"PST"}, \code{"PERT"},
#'   \code{"CEP"}, or \code{"positive"}. Auto detects the stored method
#'   for OmicsBag result objects and otherwise uses available result columns.
#' @param p_value_cutoff Adjusted-value threshold. For PST this applies to the
#'   PST adjusted-value column; for PERT it applies to empirical
#'   permutation-adjusted P-values.
#' @param elbow_point Which CEP elbow to use: \code{"first"},
#'   \code{"middle"}, or \code{"last"}.
#' @param score_column Optional result-table column used for ranking. This is
#'   useful when an OOB-weighted score is present alongside raw frequency.
#' @param p_value_column Optional adjusted-value result column. By default PST
#'   uses an PST adjusted-value column and PERT uses an empirical permutation
#'   adjusted-P column. Supply this only to override that explicit contract.
#'
#' @return Character vector of selected feature names.
#'
#' @examples
#' result_table <- data.frame(
#'   feature = c("A", "B", "C"),
#'   frequency = c(10, 8, 2),
#'   pst_p_adjust = c(0.001, 0.02, 0.5)
#' )
#' omicsbag_selected_features(result_table, method = "PST")
#'
#' @export
omicsbag_selected_features <- function(
    object,
    method = c("auto", "PST", "PERT", "CEP", "positive"),
    p_value_cutoff = 0.05,
    elbow_point = c("middle", "first", "last"),
    score_column = NULL, p_value_column = NULL) {
  method_missing <- missing(method)
  elbow_missing <- missing(elbow_point)
  result <- if (is.list(object) && !is.data.frame(object)) {
    object$results
  } else {
    object
  }
  requested_method <- if (method_missing) "auto" else match.arg(method)
  if (!is.data.frame(result) ||
      !all(c("feature", "frequency") %in% names(result))) {
    stop("object must contain an OmicsBag results data frame")
  }
  method <- requested_method
  if (elbow_missing && is.list(object) && !is.null(object$settings$cep_elbow)) {
    elbow_point <- as.character(object$settings$cep_elbow)[1L]
  }
  elbow_point <- match.arg(elbow_point)
  if (!is.numeric(p_value_cutoff) || length(p_value_cutoff) != 1L ||
      !is.finite(p_value_cutoff) || p_value_cutoff < 0 ||
      p_value_cutoff > 1) {
    stop("p_value_cutoff must be one finite number between 0 and 1")
  }

  active_column <- if (!is.null(score_column)) {
    if (!is.character(score_column) || length(score_column) != 1L ||
        !score_column %in% names(result)) stop("score_column was not found in result")
    score_column
  } else if ("score" %in% names(result)) {
    "score"
  } else {
    "frequency"
  }
  active_score <- as.numeric(result[[active_column]])
  result <- result[
    order(active_score, decreasing = TRUE),
    ,
    drop = FALSE
  ]
  active_score <- as.numeric(result[[active_column]])
  if (method == "auto") {
    stored_method <- if (is.list(object) && !is.null(object$settings))
      as.character(object$settings$selection_method)[1L] else NULL
    if (!is.null(stored_method) && stored_method %in% c("PERT", "PST", "CEP")) {
      method <- stored_method
    } else if (is.list(object) && !is.data.frame(object)) {
      stop("Cannot infer selection method from this object; supply method explicitly.")
    } else {
      signatures <- c(
        PST = "pst_p_adjust" %in% names(result),
        PERT = "p_adjust" %in% names(result),
        CEP = "elbow_point" %in% names(result)
      )
      detected <- names(signatures)[signatures]
      if (length(detected) > 1L) {
        stop(
          "method='auto' is ambiguous for this result data frame (detected: ",
          paste(detected, collapse = ", "), "). Supply method explicitly.",
          call. = FALSE
        )
      }
      method <- if (length(detected)) detected else "positive"
    }
  }

  if (identical(method, "CEP") && is.list(object) &&
      is.null(score_column) && elbow_missing &&
      !is.null(object$selection) &&
      identical(object$selection$method, "CEP") &&
      !is.null(object$selection$selected_features)) {
    return(as.character(object$selection$selected_features))
  }

  if (method == "positive") {
    return(as.character(result$feature[active_score > 0]))
  }
  if (!nrow(result)) return(character())
  if (method %in% c("PST", "PERT")) {
    p_column <- if (!is.null(p_value_column)) {
      p_value_column
    } else if (method == "PST") {
      "pst_p_adjust"
    } else {
      "p_adjust"
    }
    if (!is.character(p_column) || length(p_column) != 1L ||
        !p_column %in% names(result)) {
      stop(method, " selection requires adjusted-value column '", p_column, "'")
    }
    return(as.character(
      result$feature[
        is.finite(result[[p_column]]) & result[[p_column]] <= p_value_cutoff
      ]
    ))
  }
  if (!"elbow_point" %in% names(result)) {
    if (!nrow(result)) {
      return(character())
    }
    stop("CEP selection requires an elbow_point column")
  }
  cep_selection <- .omicsbag_cep_selection(result, elbow_rule = elbow_point)
  as.character(cep_selection$selected_features)
}

