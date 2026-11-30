# Database-agnostic interaction-network prior engine.

.read_prior_table <- function(x, label) {
  .omicsbag_read_tabular_data(x, format = "auto", label = label)
}

.coerce_prior_numeric <- function(x, label) {
  raw <- as.character(x)
  value <- suppressWarnings(as.numeric(raw))
  bad <- is.na(value) | !is.finite(value) | value <= 0
  if (any(bad)) {
    examples <- paste(utils::head(unique(raw[bad]), 5L), collapse = ", ")
    stop(label, " must contain finite strictly positive numeric values; invalid values include: ",
         examples, call. = FALSE)
  }
  value
}

.align_canonical_ids <- function(feature_names, feature_ids, label,
                                 feature_id_pattern = NULL,
                                 duplicate_canonical_action = c("error", "allow")) {
  duplicate_canonical_action <- match.arg(duplicate_canonical_action)
  if (is.null(feature_ids)) {
    ids <- feature_names
    if (!is.null(feature_id_pattern)) {
      if (!is.character(feature_id_pattern) || length(feature_id_pattern) != 1L ||
          is.na(feature_id_pattern) || !nzchar(feature_id_pattern)) {
        stop("feature_id_pattern must be NULL or one non-empty regular expression.")
      }
      ids <- sub(feature_id_pattern, "", ids)
    }
    if (anyNA(ids) || any(!nzchar(ids))) stop(label, " produced missing or empty canonical IDs.")
    if (duplicate_canonical_action == "error" && anyDuplicated(ids)) {
      stop(label, " maps multiple features to the same canonical ID.", call. = FALSE)
    }
    out <- stats::setNames(ids, feature_names)
    attr(out, "duplicate_canonical_count") <- sum(duplicated(ids))
    return(out)
  }
  if (!is.character(feature_ids)) stop(label, " must be character.")
  if (!is.null(names(feature_ids))) {
    if (anyNA(names(feature_ids)) || any(!nzchar(names(feature_ids))) ||
        anyDuplicated(names(feature_ids)) ||
        !setequal(names(feature_ids), feature_names)) {
      stop("Named ", label,
           " must exactly cover feature_names with unique, non-empty names and no extras.")
    }
    ids <- unname(feature_ids[feature_names])
    if (anyNA(ids) || any(!nzchar(ids))) stop(label, " contains missing or empty canonical IDs.")
    if (duplicate_canonical_action == "error" && anyDuplicated(ids)) {
      stop(label, " maps multiple features to the same canonical ID.", call. = FALSE)
    }
    out <- stats::setNames(ids, feature_names)
    attr(out, "duplicate_canonical_count") <- sum(duplicated(ids))
    return(out)
  }
  if (length(feature_ids) != length(feature_names)) {
    stop(label, " must have the same length as feature_names.")
  }
  if (anyNA(feature_ids) || any(!nzchar(feature_ids))) {
    stop(label, " contains missing or empty canonical IDs.")
  }
  if (duplicate_canonical_action == "error" && anyDuplicated(feature_ids)) {
    stop(label, " maps multiple features to the same canonical ID.", call. = FALSE)
  }
  out <- stats::setNames(feature_ids, feature_names)
  attr(out, "duplicate_canonical_count") <- sum(duplicated(feature_ids))
  out
}

.require_prior_columns <- function(x, columns, label) {
  missing <- setdiff(columns, names(x))
  if (length(missing)) {
    stop(label, " is missing required columns: ", paste(missing, collapse = ", "))
  }
  if (!nrow(x)) stop(label, " is empty.")
  invisible(x)
}

#' Build a bounded prior from a canonical interaction table
#'
#' Interaction evidence is summarized with the generalized weighted-degree
#' centrality of Opsahl, Agneessens and Skvoretz (2010):
#' 
#'   C_alpha(i) = k_i * (s_i / k_i)^alpha
#'
#' where k_i is endpoint degree and s_i is endpoint strength.  The default
#' alpha=0.5 gives equal emphasis to number of interactions and edge strength.
#' For a binary network (all edge weights equal one), the score
#' reduces to ordinary degree, so database-specific evidence scores should be
#' used when a source provides them.
#'
#' @param feature_names Feature names required by the model.
#' @param interactions A data.frame or TSV/CSV path.
#' @param feature_ids Optional IDs aligned to feature_names; otherwise feature
#'   names are matched directly to source/target IDs.
#' @param feature_id_pattern Optional regex removed from feature names when
#'   `feature_ids` is NULL.
#' @param source_col,target_col Column names for edge endpoints.
#' @param weight_col Optional strictly positive edge-weight column.
#' @param direction Either \code{"both"}, \code{"out"}, or \code{"in"}.
#' @param edge_mode Whether the supplied edges are \code{"directed"} or
#'   \code{"undirected"}; reverse undirected rows are treated as duplicates.
#' @param duplicate_action How duplicate edges are aggregated: \code{"error"},
#'   \code{"max"} (default), \code{"mean"}, or \code{"sum"}.
#' @param self_loop_action How self-loops are handled: \code{"drop"}
#'   (default), \code{"error"}, or \code{"keep"}.
#' @param centrality_alpha Non-negative Opsahl tuning parameter. OmicsBag uses
#'   alpha=0.5 by default to balance degree and edge strength.
#' @param duplicate_canonical_action How to handle multiple assay features
#'   mapping to one canonical biological ID: \code{"error"} (default) stops,
#'   while \code{"allow"} keeps the duplicated mapping and records it.
#' @param strength Non-negative strength for bounded prior construction.
#' @param lower,upper Final prior-weight bounds satisfying \code{0 < lower < 1 < upper}.
#' @param return_report Return mapping/edge diagnostics instead of only weights.
#' @return A named prior vector or diagnostics with \code{return_report = TRUE}.
#' @references Opsahl T, Agneessens F, Skvoretz J. Node centrality in weighted
#'   networks: Generalizing degree and shortest paths. Social Networks. 2010;
#'   32:245-251.
#' @noRd
get_network_prior <- function(
    feature_names, interactions, feature_ids = NULL, feature_id_pattern = NULL,
    source_col = "source", target_col = "target", weight_col = NULL,
    direction = c("both", "out", "in"),
    edge_mode = c("directed", "undirected"),
    duplicate_action = c("max", "error", "mean", "sum"),
    self_loop_action = c("drop", "error", "keep"),
    centrality_alpha = 0.5, strength = 0.5,
    lower = 0.5, upper = 2, return_report = FALSE,
    duplicate_canonical_action = c("error", "allow")) {
  direction <- match.arg(direction)
  edge_mode <- match.arg(edge_mode)
  if (edge_mode == "undirected" && direction != "both") {
    stop("edge_mode='undirected' requires direction='both'.")
  }
  duplicate_action <- match.arg(duplicate_action)
  self_loop_action <- match.arg(self_loop_action)
  duplicate_canonical_action <- match.arg(duplicate_canonical_action)
  if (!is.numeric(centrality_alpha) || length(centrality_alpha) != 1L ||
      !is.finite(centrality_alpha) || centrality_alpha < 0) {
    stop("centrality_alpha must be one finite non-negative number.", call. = FALSE)
  }
  if (!is.character(feature_names) || !length(feature_names) ||
      anyNA(feature_names) || any(feature_names == "") ||
      anyDuplicated(feature_names)) {
    stop("feature_names must contain unique, non-empty names.")
  }
  edges <- .read_prior_table(interactions, "interactions")
  .require_prior_columns(edges, c(source_col, target_col), "interactions")
  source <- as.character(edges[[source_col]])
  target <- as.character(edges[[target_col]])
  if (anyNA(source) || any(source == "") || anyNA(target) || any(target == "")) {
    stop("Interaction source and target identifiers must be non-empty.")
  }
  if (is.null(weight_col)) {
    edge_weight <- rep(1, nrow(edges))
  } else {
    .require_prior_columns(edges, weight_col, "interactions")
    edge_weight <- .coerce_prior_numeric(
      edges[[weight_col]], paste0("Interaction column '", weight_col, "'")
    )
  }
  self_loop <- source == target
  self_loop_count <- sum(self_loop)
  if (self_loop_action == "error" && self_loop_count) {
    stop("Self-loop interaction edges detected.")
  }
  if (self_loop_action == "drop" && self_loop_count) {
    keep <- !self_loop
    source <- source[keep]
    target <- target[keep]
    edge_weight <- edge_weight[keep]
  }
  duplicate_key <- if (edge_mode == "directed") {
    paste(source, target, sep = "\r")
  } else {
    paste(pmin(source, target), pmax(source, target), sep = "\r")
  }
  duplicate_count <- sum(duplicated(duplicate_key))
  if (duplicate_count) {
    if (duplicate_action == "error") stop("Duplicate interaction edges detected.")
    groups <- split(seq_along(duplicate_key), duplicate_key)
    source <- vapply(groups, function(i) source[i[1]], character(1))
    target <- vapply(groups, function(i) target[i[1]], character(1))
    edge_weight <- vapply(groups, function(i) switch(
      duplicate_action,
      max = max(edge_weight[i]), mean = mean(edge_weight[i]), sum = sum(edge_weight[i])
    ), numeric(1))
  }
  ids <- .align_canonical_ids(
    feature_names, feature_ids, "feature_ids", feature_id_pattern,
    duplicate_canonical_action = duplicate_canonical_action
  )
  score_ids <- switch(
    direction,
    out = source,
    `in` = target,
    both = c(source, target)
  )
  score_weights <- switch(
    direction,
    out = edge_weight,
    `in` = edge_weight,
    both = c(edge_weight, edge_weight)
  )
  endpoint_degree <- tapply(rep(1, length(score_ids)), score_ids, sum)
  endpoint_strength <- tapply(score_weights, score_ids, sum)
  common_ids <- intersect(names(endpoint_degree), names(endpoint_strength))
  scores <- stats::setNames(numeric(length(common_ids)), common_ids)
  if (length(common_ids)) {
    k <- as.numeric(endpoint_degree[common_ids])
    strength_i <- as.numeric(endpoint_strength[common_ids])
    scores[] <- k * (strength_i / k)^centrality_alpha
  }
  feature_scores <- stats::setNames(as.numeric(scores[ids]), feature_names)
  feature_scores[!is.finite(feature_scores)] <- NA_real_
  result <- bounded_prior_weights(
    feature_scores, feature_names, strength, lower, upper, TRUE
  )
  id_present <- ids %in% unique(c(source, target))
  mapped <- ids %in% unique(score_ids)
  result$mapping <- data.frame(
    feature = feature_names,
    feature_id = unname(ids),
    id_present = id_present,
    direction_eligible = mapped,
    network_supported = mapped & is.finite(feature_scores) & feature_scores > 0,
    endpoint_degree = as.numeric(endpoint_degree[ids]),
    endpoint_strength = as.numeric(endpoint_strength[ids]),
    score = unname(result$scores),
    weight = unname(result$weights),
    stringsAsFactors = FALSE
  )
  result$report$source <- "canonical_interaction"
  result$report$source_column <- source_col
  result$report$target_column <- target_col
  result$report$weight_column <- if (is.null(weight_col)) NA_character_ else weight_col
  result$report$direction <- direction
  result$report$edge_mode <- edge_mode
  result$report$duplicate_action <- duplicate_action
  duplicate_ids <- unique(unname(ids)[duplicated(unname(ids))])
  result$report$duplicate_canonical_action <- duplicate_canonical_action
  result$report$duplicate_canonical_count <- length(duplicate_ids)
  result$report$duplicate_canonical_extra_count <- sum(duplicated(unname(ids)))
  result$report$duplicate_canonical_feature_count <- sum(unname(ids) %in% duplicate_ids)
  result$report$score_method <- "opsahl_generalized_weighted_degree"
  result$report$centrality_alpha <- centrality_alpha
  result$report$reference <- "Opsahl_Agneessens_Skvoretz_2010"
  result$report$edge_count <- nrow(edges)
  result$report$final_scored_edges <- length(edge_weight)
  result$report$self_loops_detected <- self_loop_count
  result$report$self_loops_removed <- if (self_loop_action == "drop") self_loop_count else 0L
  result$report$id_mapped <- sum(id_present)
  result$report$id_coverage <- mean(id_present)
  result$report$evidence_mapped <- sum(mapped & is.finite(feature_scores) & feature_scores > 0)
  result$report$evidence_coverage <- mean(mapped & is.finite(feature_scores) & feature_scores > 0)
  result$report$duplicate_edges_detected <- duplicate_count
  result$report$network_supported_features <- sum(result$mapping$network_supported)
  result$report$network_support_coverage <- mean(result$mapping$network_supported)
  if (!any(result$mapping$direction_eligible)) {
    stop("No feature IDs are eligible under the requested direction.")
  }
  if (mean(result$mapping$direction_eligible) < 0.05) {
    warning("Custom network feature-ID coverage is below 5%.", call. = FALSE)
  }
  if (return_report) return(result)
  weights <- result$weights
  attr(weights, "prior_report") <- result$report
  weights
}
