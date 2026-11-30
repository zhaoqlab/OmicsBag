## Ref: https://doi.org/10.1109/ICDCSW.2011.20

# Internal CEP helpers for OmicsBag.
#
# OmicsBag intentionally exposes one CEP definition only: the
# VSOLassoBag-compatible adjacent-difference Kneedle operator. Frequency and
# OOB aggregation feed different score vectors into this same operator.
# Boundary guards are retained for flat/short/no-candidate curves; the normal
# detected-elbow calculation follows the VSOLassoBag definition.

.omicsbag_kneedle_input <- function(res) {
  score_col <- if (is.data.frame(res) && "score" %in% names(res)) {
    "score"
  } else {
    "frequency"
  }
  if (is.null(res) || !is.data.frame(res) || !score_col %in% names(res)) {
    stop("res must be a data.frame containing a score or frequency column",
         call. = FALSE)
  }
  score <- suppressWarnings(as.numeric(res[[score_col]]))
  keep <- is.finite(score)
  res <- res[keep, , drop = FALSE]
  score <- score[keep]
  list(res = res, score = score)
}

.omicsbag_empty_kneedle <- function(res, difference = NULL,
                                    reason = "no_elbow") {
  n <- nrow(res)
  if (is.null(difference)) difference <- rep(0, n)
  if (length(difference) != n) difference <- rep(0, n)
  res$elbow_point <- rep("", n)
  res$difference <- as.numeric(difference)
  res$threshold <- rep(0, n)
  attr(res, "kneedle_failure_reason") <- reason
  res
}

.omicsbag_validate_kneedle_controls <- function(
    sensitivity, kneedle_auto_relax, kneedle_min_sensitivity,
    kneedle_relax_factor) {
  if (!is.numeric(sensitivity) || length(sensitivity) != 1L ||
      !is.finite(sensitivity) || sensitivity <= 0 ||
      !is.numeric(kneedle_min_sensitivity) ||
      length(kneedle_min_sensitivity) != 1L ||
      !is.finite(kneedle_min_sensitivity) ||
      kneedle_min_sensitivity <= 0 ||
      kneedle_min_sensitivity > sensitivity ||
      !is.numeric(kneedle_relax_factor) ||
      length(kneedle_relax_factor) != 1L ||
      !is.finite(kneedle_relax_factor) ||
      kneedle_relax_factor <= 0 || kneedle_relax_factor >= 1 ||
      !is.logical(kneedle_auto_relax) ||
      length(kneedle_auto_relax) != 1L || is.na(kneedle_auto_relax)) {
    stop(
      "sensitivity and kneedle_min_sensitivity must be positive, ",
      "kneedle_relax_factor must be in (0,1), and ",
      "kneedle_auto_relax must be logical",
      call. = FALSE
    )
  }
  invisible(TRUE)
}

# VSOLassoBag-compatible adjacent-difference CEP.
.omicsbag_kneedle <- function(
    res, sensitivity = 10, kneedle_auto_relax = TRUE,
    kneedle_min_sensitivity = 0.1, kneedle_relax_factor = 0.5) {
  .omicsbag_validate_kneedle_controls(
    sensitivity, kneedle_auto_relax, kneedle_min_sensitivity,
    kneedle_relax_factor
  )
  input <- .omicsbag_kneedle_input(res)
  res <- input$res
  score <- input$score

  if (nrow(res) < 3L) {
    out <- .omicsbag_empty_kneedle(res, reason = "too_few_points")
    attr(out, "kneedle_sensitivity_used") <- sensitivity
    attr(out, "kneedle_method") <- "vsolassobag"
    return(out)
  }
  if (diff(range(score)) == 0) {
    out <- .omicsbag_empty_kneedle(res, reason = "flat_curve")
    attr(out, "kneedle_sensitivity_used") <- sensitivity
    attr(out, "kneedle_method") <- "vsolassobag"
    return(out)
  }

  normalize_unit <- function(x) {
    lower <- min(x, na.rm = TRUE)
    upper <- max(x, na.rm = TRUE)
    if (!is.finite(lower) || !is.finite(upper) || upper == lower) {
      return(rep(0, length(x)))
    }
    (x - lower) / (upper - lower)
  }
  reverse_normalize <- function(x, mini, maxi) x * (maxi - mini) + mini

  ord <- order(score, decreasing = TRUE)
  res <- res[ord, , drop = FALSE]
  score <- score[ord]
  n <- length(score)

  d_x <- seq_len(n) / n
  d_y_raw <- max(score) - score
  min_y <- min(d_y_raw, na.rm = TRUE)
  max_y <- max(d_y_raw, na.rm = TRUE)
  d_x <- normalize_unit(d_x)
  d_y <- normalize_unit(d_y_raw)

  # VSOLassoBag computes adjacent first differences of the normalized curve.
  D_y <- numeric(n)
  D_y[2:n] <- diff(d_y)

  candidate_flag <- integer(n)
  localmin_flag <- integer(n)
  for (i in seq.int(2L, n - 1L)) {
    if (D_y[i] > D_y[i - 1L] && D_y[i] > D_y[i + 1L]) {
      candidate_flag[i] <- 1L
    }
    if (D_y[i] < D_y[i - 1L] && D_y[i] < D_y[i + 1L]) {
      localmin_flag[i] <- 1L
    }
  }
  candidates <- which(candidate_flag == 1L)
  localmin <- which(localmin_flag == 1L)
  if (!length(candidates)) {
    diff_plot <- reverse_normalize(D_y, min_y, max_y)
    out <- .omicsbag_empty_kneedle(
      res, difference = diff_plot, reason = "no_local_max_candidate"
    )
    attr(out, "kneedle_sensitivity_used") <- sensitivity
    attr(out, "kneedle_method") <- "vsolassobag"
    attr(out, "kneedle_candidate_positions") <- integer()
    return(out)
  }

  avediffx <- 1 / (n - 1L)
  current_s <- sensitivity
  knee_x <- integer()

  repeat {
    candidate_threshold <- D_y[candidates] - current_s * avediffx
    knee <- logical(length(candidates))

    for (ii in seq_along(candidates)) {
      left <- candidates[ii]
      right <- if (ii == length(candidates)) n else candidates[ii + 1L] - 1L
      if (right <= left) next
      first_local_min <- localmin[localmin > left & localmin <= right]
      if (length(first_local_min)) first_local_min <- first_local_min[1L]

      for (j in seq.int(left + 1L, right)) {
        if (D_y[j] < candidate_threshold[ii]) {
          knee[ii] <- TRUE
          break
        }
        if (length(first_local_min) && j >= first_local_min) break
      }
    }

    knee_x <- candidates[knee]
    if (length(knee_x) || !isTRUE(kneedle_auto_relax) ||
        current_s <= kneedle_min_sensitivity) {
      break
    }
    next_s <- max(
      kneedle_min_sensitivity,
      round(current_s * kneedle_relax_factor, 5)
    )
    if (!is.finite(next_s) || next_s >= current_s) break
    current_s <- next_s
  }

  res$elbow_point <- rep("", n)
  if (length(knee_x)) res$elbow_point[knee_x] <- "*"

  # Preserve the original plotting scale used by VSOLassoBag.
  res$difference <- reverse_normalize(D_y, min_y, max_y)
  raw_threshold <- reverse_normalize(
    D_y - current_s * avediffx, min_y, max_y
  )
  running_threshold <- 0
  res$threshold <- numeric(n)
  for (i in seq_len(n)) {
    if (res$elbow_point[i] == "*") running_threshold <- raw_threshold[i]
    res$threshold[i] <- running_threshold
  }

  attr(res, "kneedle_sensitivity_used") <- current_s
  attr(res, "kneedle_method") <- "vsolassobag"
  attr(res, "kneedle_candidate_positions") <- candidates
  attr(res, "kneedle_failure_reason") <- if (length(knee_x)) {
    "none"
  } else {
    "candidate_but_threshold_not_met"
  }
  res
}

# Select the CEP panel from an already-sorted Kneedle result.
#
# VSOLassoBag defines the selected panel as the ranked prefix strictly before
# the chosen elbow position (1:(candidate - 1)); the elbow feature itself is
# the boundary and is not selected.  Using score >= elbow_score is not
# equivalent when ties occur and also incorrectly includes the elbow feature.
#
# The original VSOLassoBag code used floor(length(candidates) / 2) to index the
# middle elbow, which is incorrect for odd counts and fails for a single elbow.
# OmicsBag intentionally keeps the repaired middle rule ceiling(n / 2).
.omicsbag_cep_selection <- function(
    res, elbow_rule = c("middle", "first", "last")) {
  elbow_rule <- match.arg(elbow_rule)
  if (!is.data.frame(res) || !"elbow_point" %in% names(res)) {
    stop("res must be a CEP result containing elbow_point", call. = FALSE)
  }
  candidates <- which(res$elbow_point == "*")
  if (!length(candidates)) {
    return(list(
      elbow_positions = integer(), chosen_position = NA_integer_,
      score_cutoff = NA_real_, selected_features = character()
    ))
  }
  chosen_index <- switch(
    elbow_rule,
    first = 1L,
    middle = ceiling(length(candidates) / 2),
    last = length(candidates)
  )
  chosen_position <- candidates[chosen_index]
  score_col <- if ("score" %in% names(res)) "score" else if (
    "frequency" %in% names(res)) "frequency" else NULL
  score_cutoff <- if (is.null(score_col)) NA_real_ else
    as.numeric(res[[score_col]][chosen_position])
  selected_rows <- if (chosen_position > 1L) {
    seq_len(chosen_position - 1L)
  } else {
    integer()
  }
  selected_features <- if ("feature" %in% names(res)) {
    as.character(res$feature[selected_rows])
  } else {
    as.character(selected_rows)
  }
  list(
    elbow_positions = as.integer(candidates),
    chosen_position = as.integer(chosen_position),
    score_cutoff = score_cutoff,
    selected_features = selected_features
  )
}
