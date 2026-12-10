.outcome_column_name <- function(column_names, index, fallback = "outcome") {
  if (!is.null(column_names) && length(column_names) >= index &&
      !is.na(column_names[index]) && nzchar(column_names[index])) {
    return(column_names[index])
  }
  paste0(fallback, "_", index)
}

.format_outcome_locations <- function(index, row_names = NULL, col_name = NULL,
                                      limit = 8L) {
  if (!length(index)) return(character())
  index <- utils::head(index, limit)
  rows <- if (!is.null(row_names) && length(row_names) >= max(index)) {
    paste0("row=", row_names[index])
  } else {
    paste0("row=", index)
  }
  if (is.null(col_name)) rows else paste0("column='", col_name, "', ", rows)
}

.stop_outcome_nonfinite <- function(values, column_name, row_names = NULL) {
  bad <- which(is.infinite(values))
  if (length(bad)) {
    location <- paste(.format_outcome_locations(
      bad, row_names, column_name
    ), collapse = "; ")
    stop(
      "Outcome column '", column_name, "' contains Inf or -Inf at ",
      location, ". All outcome values must be finite.", call. = FALSE
    )
  }
}

.prepare_omicsbag_outcome <- function(out.mat, family, positive_class = NULL,
                                      cox_event = NULL) {
  supported_families <- c(
    "gaussian", "binomial", "poisson", "multinomial", "cox", "mgaussian"
  )
  if (!is.character(family) || length(family) != 1L || is.na(family) ||
      !family %in% supported_families) {
    stop(
      "Unsupported family. Choose one of: ",
      paste(supported_families, collapse = ", "),
      call. = FALSE
    )
  }
  if (!is.null(positive_class) && family != "binomial") {
    stop("positive_class is available only for family='binomial'", call. = FALSE)
  }
  if (!is.null(cox_event) && family != "cox") {
    stop("cox_event is available only for family='cox'", call. = FALSE)
  }
  if (family == "cox" && is.null(cox_event)) cox_event <- 1
  if (family == "cox" &&
      (length(cox_event) != 1L || is.na(cox_event))) {
    stop("cox_event must be one non-missing event-status label", call. = FALSE)
  }
  if (!is.null(positive_class) &&
      (length(positive_class) != 1L || is.na(positive_class))) {
    stop("positive_class must be NULL or one non-missing class label", call. = FALSE)
  }
  if (family == "cox" && inherits(out.mat, "DataFrame") && ncol(out.mat) == 2L &&
      is.factor(out.mat[[2L]])) {
    out.mat[[2L]] <- as.character(out.mat[[2L]])
  }
  original_out <- as.matrix(out.mat)
  if (!nrow(original_out) || !ncol(original_out)) {
    stop("Outcome must contain at least one row and one column", call. = FALSE)
  }
  row_names <- rownames(original_out)
  if (is.numeric(original_out)) {
    for (j in seq_len(ncol(original_out))) {
      .stop_outcome_nonfinite(
        original_out[, j], .outcome_column_name(colnames(original_out), j),
        row_names
      )
    }
  }
  prepared <- matrix(
    NA_real_,
    nrow = nrow(original_out),
    ncol = ncol(original_out),
    dimnames = dimnames(original_out)
  )
  outcome_mapping <- list(family = family)

  if (family == "binomial") {
    if (ncol(original_out) != 1L) {
      stop(
        "Binomial outcome must contain exactly one column; received ",
        ncol(original_out), call. = FALSE
      )
    }
    y <- original_out[, 1]
    if (anyNA(y)) {
      location <- paste(.format_outcome_locations(
        which(is.na(y)), row_names,
        .outcome_column_name(colnames(original_out), 1L)
      ), collapse = "; ")
      stop("Binomial outcome contains NA at ", location, ".", call. = FALSE)
    }
    observed <- unique(y[!is.na(y)])
    if (length(observed) != 2) {
      stop(
        "Binomial outcome must contain exactly two observed classes; found ",
        length(observed), ": ", paste(observed, collapse = ", "),
        call. = FALSE
      )
    }
    observed_character <- as.character(observed)
    automatic <- is.null(positive_class)
    if (automatic) {
      if (setequal(observed_character, c("FALSE", "TRUE"))) {
        positive_label <- "TRUE"
      } else if (setequal(observed_character, c("0", "1"))) {
        positive_label <- "1"
      } else {
        stop(
          "positive_class must be supplied for binomial outcomes not coded as ",
          "0/1 or FALSE/TRUE. Observed classes: ",
          paste(sort(observed_character), collapse = ", "),
          call. = FALSE
        )
      }
    } else {
      positive_label <- as.character(positive_class)
      if (!positive_label %in% observed_character) {
        stop(
          "positive_class='", positive_label,
          "' is not present in the observed binomial classes: ",
          paste(sort(observed_character), collapse = ", "),
          call. = FALSE
        )
      }
    }
    y_character <- as.character(y)
    negative_label <- setdiff(observed_character, positive_label)[1L]
    prepared[, 1] <- as.numeric(y_character == positive_label)
    outcome_mapping <- list(
      family = family,
      encoding = data.frame(
        original_class = c(negative_label, positive_label),
        encoded_value = c(0L, 1L), stringsAsFactors = FALSE
      ),
      negative_class = negative_label,
      positive_class = positive_label,
      positive_class_was_automatic = automatic
    )
  } else if (family == "cox") {
    if (ncol(original_out) != 2L) {
      stop(
        "Cox outcome must contain exactly two columns in time/status order; received ",
        ncol(original_out), call. = FALSE
      )
    }
    time_name <- .outcome_column_name(colnames(original_out), 1L, "time")
    status_name <- .outcome_column_name(colnames(original_out), 2L, "status")
    time_raw <- original_out[, 1]
    status_raw <- original_out[, 2]
    time <- suppressWarnings(as.numeric(as.character(time_raw)))
    if (anyNA(time)) {
      location <- paste(.format_outcome_locations(
        which(is.na(time) | is.na(time_raw)), row_names, time_name
      ), collapse = "; ")
      stop("Cox time column '", time_name,
           "' contains NA or non-numeric values at ", location, ".",
           call. = FALSE)
    }
    .stop_outcome_nonfinite(time, time_name, row_names)
    if (anyNA(status_raw)) {
      location <- paste(.format_outcome_locations(
        which(is.na(status_raw)), row_names, status_name
      ), collapse = "; ")
      stop("Cox status column '", status_name, "' contains NA at ",
           location, ".", call. = FALSE)
    }
    status_character <- as.character(status_raw)
    event_label <- as.character(cox_event)
    observed_status <- sort(unique(status_character))
    if (length(observed_status) > 2L) {
      stop("Cox status column '", status_name,
           "' contains more than two observed states: ",
           paste(observed_status, collapse = ", "),
           ". Competing-risk/multi-state outcomes are not supported.",
           call. = FALSE)
    }
    if (!event_label %in% observed_status) {
      stop("cox_event='", event_label, "' is not present in Cox status column '",
           status_name, "'. Observed classes: ",
           paste(observed_status, collapse = ", "), call. = FALSE)
    }
    status <- as.numeric(status_character == event_label)
    if (sum(status == 1) < 2L) {
      stop("Cox status column '", status_name,
           "' defines fewer than two observed events using cox_event='",
           event_label, "'.", call. = FALSE)
    }
    prepared[, 1] <- time
    prepared[, 2] <- status
    colnames(prepared) <- c("time", "status")
    outcome_mapping <- list(
      family = family,
      input_columns = colnames(original_out),
      internal_columns = c("time", "status"),
      event_status = event_label,
      status_encoding = data.frame(
        original_status = observed_status,
        encoded_status = as.integer(observed_status == event_label),
        stringsAsFactors = FALSE
      )
    )
  } else if (family == "multinomial") {
    if (ncol(original_out) != 1L) {
      stop(
        "Multinomial outcome must contain exactly one column; received ",
        ncol(original_out), call. = FALSE
      )
    }
    y <- original_out[, 1]
    if (anyNA(y)) {
      location <- paste(.format_outcome_locations(
        which(is.na(y)), row_names,
        .outcome_column_name(colnames(original_out), 1L)
      ), collapse = "; ")
      stop("Multinomial outcome contains NA at ", location, ".", call. = FALSE)
    }
    observed <- sort(unique(as.character(y[!is.na(y)])))
    if (length(observed) < 3L) {
      stop(
        "Multinomial outcome requires at least three observed classes; found ",
        length(observed), ": ", paste(observed, collapse = ", "),
        ". Use family='binomial' for two classes.", call. = FALSE
      )
    }
    prepared[, 1] <- match(as.character(y), observed)
    outcome_mapping <- list(
      family = family,
      encoding = data.frame(
        original_class = observed,
        encoded_value = seq_along(observed), stringsAsFactors = FALSE
      )
    )
  } else {
    if (family %in% c("gaussian", "poisson") && ncol(original_out) != 1L) {
      stop(family, " models require exactly one outcome column")
    }
    if (family == "mgaussian" && ncol(original_out) < 2L) {
      stop("mgaussian models require at least two outcome columns")
    }
    for (i in seq_len(ncol(original_out))) {
      column_name <- .outcome_column_name(colnames(original_out), i)
      source_values <- original_out[, i]
      if (anyNA(source_values)) {
        location <- paste(.format_outcome_locations(
          which(is.na(source_values)), row_names, column_name
        ), collapse = "; ")
        stop("Outcome column '", column_name, "' contains NA at ",
             location, ".", call. = FALSE)
      }
      prepared[, i] <- suppressWarnings(
        as.numeric(as.character(source_values))
      )
      if (anyNA(prepared[, i])) {
        bad <- which(is.na(prepared[, i]))
        location <- paste(.format_outcome_locations(
          bad, row_names, column_name
        ), collapse = "; ")
        stop("Outcome column '", column_name,
             "' contains non-numeric values at ", location, ".",
             call. = FALSE)
      }
      .stop_outcome_nonfinite(prepared[, i], column_name, row_names)
    }
  }

  if (anyNA(prepared)) {
    stop(
      "Outcome contains missing values or values that could not be converted",
      " to the numeric representation required by family='", family, "'",
      call. = FALSE
    )
  }
  if (any(!is.finite(prepared))) {
    stop("Outcome contains Inf or -Inf; all outcome values must be finite", call. = FALSE)
  }
  if (family == "cox") {
    if (any(prepared[, 1] < 0)) {
      stop("Cox event times must be finite and non-negative", call. = FALSE)
    }
    if (length(unique(prepared[, 1])) < 2L) {
      stop("Cox event times must contain at least two distinct values", call. = FALSE)
    }
  }
  if (family == "poisson") {
    if (any(prepared[, 1] < 0)) {
      stop("Poisson outcomes must be finite and non-negative", call. = FALSE)
    }
    non_integer <- which(abs(prepared[, 1] - round(prepared[, 1])) >
                           sqrt(.Machine$double.eps))
    if (length(non_integer)) {
      location <- paste(.format_outcome_locations(
        non_integer, row_names,
        .outcome_column_name(colnames(original_out), 1L)
      ), collapse = "; ")
      warning(
        "Poisson outcome contains non-integer counts at ", location,
        ". Poisson models are intended for integer counts; values are retained.",
        call. = FALSE
      )
    }
  }

  attr(prepared, "outcome_mapping") <- outcome_mapping
  prepared
}
