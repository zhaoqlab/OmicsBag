# Generic user-supplied biological prior sources.
#
# Storage format and evidence semantics are deliberately separated. OmicsBag
# accepts tabular data frames or common serialized table formats, then requires
# one of a small number of explicit evidence schemas. Native database files
# with database-specific nested structures must first be exported to one of
# these schemas; OmicsBag does not guess biological meaning from arbitrary JSON
# or text layouts.

.omicsbag_detect_table_format <- function(path, format = "auto") {
  allowed <- c("auto", "tsv", "txt", "tab", "tab2", "mitab", "csv", "json", "jsonl", "ndjson", "gmt")
  if (!is.character(format) || length(format) != 1L || is.na(format) ||
      !format %in% allowed) {
    stop("format must be one of: auto, tsv, txt, tab, tab2, mitab, csv, json, jsonl, ndjson, gmt.", call. = FALSE)
  }
  if (format %in% c("txt", "tab", "tab2", "mitab")) format <- "tsv"
  if (format %in% c("jsonl", "ndjson")) format <- "jsonl"
  if (format != "auto") return(format)
  bare <- sub("\\.gz$", "", path, ignore.case = TRUE)
  ext <- tolower(sub("^.*\\.", "", bare))
  if (!grepl("\\.", basename(bare), fixed = FALSE)) ext <- ""
  if (ext %in% c("tsv", "tab", "tab2", "mitab", "txt")) return("tsv")
  if (ext == "csv") return("csv")
  if (ext == "json") return("json")
  if (ext %in% c("jsonl", "ndjson")) return("jsonl")
  if (ext == "gmt") return("gmt")
  stop(
    "Could not infer table format from file extension. Use .tsv/.txt/.tab2/.mitab/.csv/.json/.jsonl/.gmt ",
    "(optionally .gz) or set format explicitly.", call. = FALSE
  )
}

.omicsbag_json_to_data_frame <- function(object, json_key = NULL, label = "data") {
  if (!is.null(json_key)) {
    if (!is.character(json_key) || length(json_key) != 1L || is.na(json_key) ||
        !nzchar(json_key)) {
      stop("json_key must be NULL or one non-empty top-level JSON key.", call. = FALSE)
    }
    if (!is.list(object) || is.null(names(object)) || !json_key %in% names(object)) {
      stop(label, " JSON does not contain top-level key '", json_key, "'.", call. = FALSE)
    }
    object <- object[[json_key]]
  }
  if (is.data.frame(object)) return(object)

  # jsonlite commonly simplifies an object-of-equal-length vectors to a list.
  if (is.list(object) && length(object) && !is.null(names(object)) &&
      all(vapply(object, function(z) is.atomic(z) || is.factor(z), logical(1)))) {
    lens <- vapply(object, length, integer(1))
    if (length(unique(lens)) == 1L) {
      return(as.data.frame(object, stringsAsFactors = FALSE, check.names = FALSE))
    }
  }

  # Also accept an object keyed by record IDs, a common REST/database JSON shape:
  # {"interaction_1": {"a":"TP53","b":"MDM2"}, ...}.
  if (is.list(object) && length(object) && !is.null(names(object)) &&
      all(vapply(object, is.list, logical(1)))) {
    fields <- lapply(object, names)
    if (all(vapply(fields, function(z) !is.null(z) && length(z), logical(1)))) {
      common <- Reduce(intersect, fields)
      if (length(common) && all(vapply(object, function(rec) {
        all(vapply(rec[common], function(v) is.atomic(v) && length(v) == 1L, logical(1)))
      }, logical(1)))) {
        rows <- lapply(seq_along(object), function(i) {
          rec <- object[[i]]
          out <- as.data.frame(rec[common], stringsAsFactors = FALSE, check.names = FALSE)
          out$.json_record_id <- names(object)[[i]]
          out
        })
        return(do.call(rbind, rows))
      }
    }
  }

  # Accept one obvious tabular payload when the root object wraps the records.
  if (is.null(json_key) && is.list(object) && !is.null(names(object))) {
    preferred <- intersect(c("data", "records", "edges", "memberships", "scores", "mapping"),
                           names(object))
    tabular <- preferred[vapply(preferred, function(k) is.data.frame(object[[k]]), logical(1))]
    if (length(tabular) == 1L) return(object[[tabular]])
    if (length(tabular) > 1L) {
      stop(label, " JSON contains multiple tabular payloads (",
           paste(tabular, collapse = ", "), "); set json_key explicitly.", call. = FALSE)
    }
  }
  stop(
    label, " JSON must be a row-record array, a column-oriented table, or an object ",
    "containing one tabular key such as data/records/edges/memberships/scores. ",
    "For other native JSON layouts, convert them to an OmicsBag evidence schema first.",
    call. = FALSE
  )
}

.omicsbag_read_tabular_data <- function(x, format = "auto", json_key = NULL,
                                        label = "data", header = TRUE, delimiter = NULL) {
  if (is.data.frame(x)) return(x)
  if (!is.character(x) || length(x) != 1L || is.na(x) || !file.exists(x)) {
    stop(label, " must be a data.frame or an existing table file path.", call. = FALSE)
  }
  if (!is.logical(header) || length(header) != 1L || is.na(header)) {
    stop("header must be TRUE or FALSE.", call. = FALSE)
  }
  if (!is.null(delimiter) && (!is.character(delimiter) || length(delimiter) != 1L ||
                              is.na(delimiter) || nchar(delimiter) > 1L)) {
    stop("delimiter must be NULL, one character, or '' for whitespace splitting.",
         call. = FALSE)
  }
  fmt <- .omicsbag_detect_table_format(x, format)
  is_gz <- grepl("\\.gz$", x, ignore.case = TRUE)
  if (fmt == "gmt") {
    con <- if (is_gz) gzfile(x, open = "rt") else file(x, open = "rt")
    on.exit(close(con), add = TRUE)
    lines <- readLines(con, warn = FALSE, encoding = "UTF-8")
    lines <- lines[nzchar(lines)]
    if (!length(lines)) stop(label, " GMT file is empty.", call. = FALSE)
    parts <- strsplit(lines, "\t", fixed = TRUE)
    bad <- which(vapply(parts, length, integer(1)) < 3L)
    if (length(bad)) {
      stop(label, " GMT row(s) have fewer than 3 tab-separated fields; first bad row: ",
           bad[[1L]], ".", call. = FALSE)
    }
    rows <- lapply(parts, function(z) {
      genes <- z[-c(1L, 2L)]
      genes <- genes[nzchar(genes)]
      if (!length(genes)) return(NULL)
      data.frame(feature_id = genes, set_id = z[[1L]], description = z[[2L]],
                 stringsAsFactors = FALSE)
    })
    rows <- rows[!vapply(rows, is.null, logical(1))]
    if (!length(rows)) stop(label, " GMT contains no gene-set memberships.", call. = FALSE)
    out <- do.call(rbind, rows)
  } else if (fmt == "jsonl") {
    if (!requireNamespace("jsonlite", quietly = TRUE)) {
      stop("Reading JSON/JSONL requires the 'jsonlite' package.", call. = FALSE)
    }
    con <- if (is_gz) gzfile(x, open = "rt") else file(x, open = "rt")
    on.exit(close(con), add = TRUE)
    lines <- readLines(con, warn = FALSE, encoding = "UTF-8")
    lines <- lines[nzchar(trimws(lines))]
    if (!length(lines)) stop(label, " JSONL file is empty.", call. = FALSE)
    rows <- lapply(seq_along(lines), function(i) {
      object <- tryCatch(
        jsonlite::fromJSON(lines[[i]], simplifyDataFrame = TRUE,
                           simplifyVector = TRUE, simplifyMatrix = FALSE),
        error = function(e) stop(label, " JSONL row ", i, " is invalid JSON: ",
                                 conditionMessage(e), call. = FALSE)
      )
      row <- .omicsbag_json_to_data_frame(object, json_key = json_key,
                                           label = paste0(label, " JSONL row ", i))
      if (nrow(row) != 1L) {
        stop(label, " JSONL row ", i,
             " must represent exactly one tabular record.", call. = FALSE)
      }
      row
    })
    all_names <- unique(unlist(lapply(rows, names), use.names = FALSE))
    rows <- lapply(rows, function(row) {
      missing <- setdiff(all_names, names(row))
      for (nm in missing) row[[nm]] <- NA
      row[, all_names, drop = FALSE]
    })
    out <- do.call(rbind, rows)
  } else if (fmt == "json") {
    if (!requireNamespace("jsonlite", quietly = TRUE)) {
      stop("Reading JSON requires the 'jsonlite' package.", call. = FALSE)
    }
    con <- if (is_gz) gzfile(x, open = "rt") else file(x, open = "rt")
    on.exit(close(con), add = TRUE)
    text <- paste(readLines(con, warn = FALSE, encoding = "UTF-8"), collapse = "\n")
    if (!nzchar(text)) stop(label, " JSON file is empty.", call. = FALSE)
    object <- jsonlite::fromJSON(text, simplifyDataFrame = TRUE,
                                 simplifyVector = TRUE, simplifyMatrix = FALSE)
    out <- .omicsbag_json_to_data_frame(object, json_key = json_key, label = label)
  } else {
    sep <- if (!is.null(delimiter)) delimiter else if (fmt == "csv") "," else "\t"
    con <- if (is_gz) gzfile(x, open = "rt") else x
    if (is_gz) on.exit(close(con), add = TRUE)
    out <- utils::read.table(
      con, header = header, sep = sep, quote = "\"", comment.char = "",
      stringsAsFactors = FALSE, check.names = FALSE, fill = TRUE
    )
  }
  if (!is.data.frame(out) || !nrow(out)) {
    stop(label, " must contain at least one tabular record.", call. = FALSE)
  }
  out
}

.omicsbag_standardize_source_columns <- function(data, columns, required, optional,
                                                  label) {
  if (is.null(columns)) columns <- character()
  if (is.list(columns) && !is.character(columns)) columns <- unlist(columns, use.names = TRUE)
  if (!is.character(columns) || (length(columns) && is.null(names(columns))) ||
      anyNA(columns) || any(!nzchar(columns)) || anyNA(names(columns)) ||
      any(!nzchar(names(columns))) || anyDuplicated(names(columns))) {
    stop("columns must be NULL or a uniquely named character vector/list mapping canonical names to input columns.",
         call. = FALSE)
  }
  allowed <- c(required, optional)
  unknown <- setdiff(names(columns), allowed)
  if (length(unknown)) {
    stop(label, " columns contains unsupported canonical name(s): ",
         paste(unknown, collapse = ", "), ".", call. = FALSE)
  }
  out <- data
  for (canonical in allowed) {
    actual <- if (canonical %in% names(columns)) unname(columns[[canonical]]) else canonical
    if (actual %in% names(data)) out[[canonical]] <- data[[actual]]
  }
  missing <- setdiff(required, names(out))
  if (length(missing)) {
    stop(label, " is missing required canonical column(s): ",
         paste(missing, collapse = ", "),
         ". Rename columns or supply columns=c(canonical='input_column').", call. = FALSE)
  }
  out
}

.omicsbag_validate_character_columns <- function(data, columns, label) {
  for (nm in columns) {
    value <- as.character(data[[nm]])
    if (anyNA(value) || any(!nzchar(value))) {
      stop(label, " column '", nm, "' may not contain missing/empty values.", call. = FALSE)
    }
    data[[nm]] <- value
  }
  data
}

.omicsbag_validate_score_column <- function(x, label, strictly_positive = FALSE) {
  value <- suppressWarnings(as.numeric(as.character(x)))
  bad <- !is.finite(value)
  if (strictly_positive) bad <- bad | value <= 0
  if (any(bad)) {
    examples <- paste(utils::head(unique(as.character(x)[bad]), 5L), collapse = ", ")
    requirement <- if (strictly_positive) "finite strictly positive" else "finite numeric"
    stop(label, " must contain ", requirement, " values; invalid examples: ", examples,
         call. = FALSE)
  }
  value
}

#' Define a user-supplied biological prior source
#'
#' Converts a data.frame or a TSV/TXT/CSV/JSON/JSONL/JSONL/GMT file into one of OmicsBag's
#' explicit evidence schemas. Storage format does not determine the scoring
#' formula: 
#' \itemize{
#'   \item interaction: source_id, target_id, optional weight; Opsahl weighted degree.
#'   \item pathway: feature_id, set_id; PADOG gene/set-frequency specificity.
#'   \item regulatory_score: regulator_id, target_id, score; quantitative target-level scores are
#'     oriented so larger means stronger and averaged per regulator.
#'   \item feature_score: feature_id, score; supplied feature-level scores are
#'     rank-transformed into bounded priors.
#' }
#' Native database files with other schemas must be exported to one of these
#' tabular contracts. JSON may be a row-record array, a column-oriented object, an object keyed by
#' record IDs, or a wrapper containing one tabular key; use json_key when needed.
#'
#' @param data A data.frame or path to .tsv, .txt, .tab2/.mitab, .csv, .json,
#'   .jsonl/.ndjson, or .gmt; .gz variants are also accepted.
#' @param evidence_type One of interaction, pathway, regulatory_score, feature_score.
#' @param evidence_class Optional evidence-class label used only when combining multiple
#'   custom sources. NULL uses the evidence_type default; it does not change the scoring formula.
#' @param id_type Identifier namespace used by source feature IDs. "target_id"
#'   means match the target_id column from feature_mapping directly.
#' @param omics_type Optional compatible omics type(s).
#' @param omics_groups Optional compatible integrated-data block label(s).
#' @param format Storage format; "auto" infers from file extension.
#' @param json_key Optional top-level JSON key containing the records.
#' @param header For delimited text files, whether the first row contains column names.
#'   With header=FALSE, columns are named V1, V2, ... and can be remapped with columns.
#' @param delimiter Optional delimiter override for text files. NULL uses comma for CSV
#'   and tab for TSV/TXT; use an empty string for whitespace-delimited text.
#' @param columns Optional named mapping from canonical schema columns to input
#'   column names, e.g. c(source_id="protein1", target_id="protein2",
#'   weight="combined_score").
#' @param score_direction For regulatory_score/feature_score evidence, whether larger
#'   raw values mean stronger evidence ("higher"), smaller values mean stronger
#'   evidence ("lower"), or absolute magnitude represents strength ("absolute").
#' @param direction,edge_mode,duplicate_action,self_loop_action Interaction-network
#'   options used by the internal interaction scorer.
#' @param centrality_alpha Non-negative centrality exponent passed to
#'   the internal interaction scorer.
#' @return An OmicsBag custom-source definition suitable for custom_sources.
#' @export
omicsbag_custom_source <- function(
    data,
    evidence_type = c("interaction", "pathway", "regulatory_score", "feature_score"),
    evidence_class = NULL,
    id_type = "target_id",
    omics_type = NULL,
    omics_groups = NULL,
    format = c("auto", "tsv", "txt", "tab", "tab2", "mitab", "csv", "json", "jsonl", "ndjson", "gmt"),
    json_key = NULL,
    header = TRUE,
    delimiter = NULL,
    columns = NULL,
    score_direction = c("higher", "lower", "absolute"),
    direction = c("both", "out", "in"),
    edge_mode = c("undirected", "directed"),
    duplicate_action = c("max", "error", "mean", "sum"),
    self_loop_action = c("drop", "error", "keep"),
    centrality_alpha = 0.5) {
  score_direction_missing <- missing(score_direction)
  if (length(evidence_type) == 1L && identical(as.character(evidence_type), "regulatory")) {
    stop(
      "evidence_type='regulatory' was renamed to 'regulatory_score' to make clear that ",
      "the generic formula requires quantitative regulator-target edge scores. ",
      "For binary/directed regulatory networks, use evidence_type='interaction' with ",
      "edge_mode='directed' and an appropriate direction.",
      call. = FALSE
    )
  }
  evidence_type <- match.arg(evidence_type)
  format <- match.arg(format)
  if (format %in% c("txt", "tab", "tab2", "mitab")) format <- "tsv"
  if (format %in% c("jsonl", "ndjson")) format <- "jsonl"
  if (evidence_type == "regulatory_score" && score_direction_missing) {
    stop("Custom regulatory_score evidence requires explicit score_direction = 'higher', 'lower', or 'absolute'.",
         call. = FALSE)
  }
  score_direction <- match.arg(score_direction)
  direction <- match.arg(direction)
  edge_mode <- match.arg(edge_mode)
  duplicate_action <- match.arg(duplicate_action)
  self_loop_action <- match.arg(self_loop_action)
  if (!is.character(id_type) || length(id_type) != 1L || is.na(id_type) || !nzchar(id_type)) {
    stop("id_type must be one non-empty identifier namespace.", call. = FALSE)
  }
  id_type <- tolower(gsub("[^A-Za-z0-9]+", "_", id_type))
  if (!is.null(omics_type)) omics_type <- .omicsbag_normalize_omics_type(omics_type)
  if (!is.null(omics_groups) && (!is.character(omics_groups) || anyNA(omics_groups) ||
                                 any(!nzchar(omics_groups)))) {
    stop("omics_groups must contain non-empty labels.", call. = FALSE)
  }
  x <- .omicsbag_read_tabular_data(data, format = format, json_key = json_key,
                                   label = "custom source data", header = header,
                                   delimiter = delimiter)
  schema <- switch(
    evidence_type,
    interaction = list(required = c("source_id", "target_id"), optional = "weight"),
    pathway = list(required = c("feature_id", "set_id"), optional = character()),
    regulatory_score = list(required = c("regulator_id", "target_id", "score"), optional = character()),
    feature_score = list(required = c("feature_id", "score"), optional = character())
  )
  x <- .omicsbag_standardize_source_columns(
    x, columns, schema$required, schema$optional,
    paste0("custom ", evidence_type, " source")
  )
  id_columns <- switch(
    evidence_type,
    interaction = c("source_id", "target_id"),
    pathway = c("feature_id", "set_id"),
    regulatory_score = c("regulator_id", "target_id"),
    feature_score = "feature_id"
  )
  x <- .omicsbag_validate_character_columns(x, id_columns,
                                            paste0("custom ", evidence_type, " source"))
  if (evidence_type == "interaction" && "weight" %in% names(x)) {
    x$weight <- .omicsbag_validate_score_column(x$weight, "interaction weight",
                                                strictly_positive = TRUE)
  }
  if (evidence_type %in% c("regulatory_score", "feature_score")) {
    x$score <- .omicsbag_validate_score_column(x$score, paste0(evidence_type, " score"))
  }
  if (!is.numeric(centrality_alpha) || length(centrality_alpha) != 1L ||
      !is.finite(centrality_alpha) || centrality_alpha < 0) {
    stop("centrality_alpha must be one finite non-negative number.", call. = FALSE)
  }
  default_class <- switch(evidence_type,
                          interaction = "interaction",
                          pathway = "pathway",
                          regulatory_score = "regulatory",
                          feature_score = "feature_score")
  if (is.null(evidence_class)) {
    evidence_class <- default_class
  } else if (!is.character(evidence_class) || length(evidence_class) != 1L ||
             is.na(evidence_class) || !nzchar(evidence_class)) {
    stop("evidence_class must be NULL or one non-empty string.", call. = FALSE)
  }
  out <- list(
    data = x,
    evidence_type = evidence_type,
    evidence_class = evidence_class,
    id_type = id_type,
    omics_type = omics_type,
    omics_groups = omics_groups,
    score_direction = score_direction,
    direction = direction,
    edge_mode = edge_mode,
    duplicate_action = duplicate_action,
    self_loop_action = self_loop_action,
    centrality_alpha = centrality_alpha,
    input_format = if (is.data.frame(data)) "data.frame" else .omicsbag_detect_table_format(data, format),
    json_key = json_key, header = header, delimiter = delimiter
  )
  class(out) <- c("omicsbag_custom_source", "list")
  out
}

.omicsbag_orient_scores <- function(score, score_direction) {
  switch(score_direction,
         higher = score,
         lower = -score,
         absolute = abs(score),
         stop("Unknown score_direction.", call. = FALSE))
}

#' Build a prior from generic pathway memberships
#'
#' @param feature_names Model feature names.
#' @param memberships data.frame or supported table path.
#' @param feature_ids Optional source IDs aligned to feature_names.
#' @param feature_col,set_col Membership columns.
#' @param format,json_key Input storage options.
#' @param strength,lower,upper Bounded-prior parameters.
#' @param return_report Return diagnostics.
#' @param duplicate_canonical_action How duplicated aligned biological IDs are handled.
#' @noRd
get_pathway_prior <- function(
    feature_names, memberships, feature_ids = NULL,
    feature_col = "feature_id", set_col = "set_id",
    format = "auto", json_key = NULL,
    strength = 0.5, lower = 0.5, upper = 2, return_report = FALSE,
    duplicate_canonical_action = c("error", "allow")) {
  duplicate_canonical_action <- match.arg(duplicate_canonical_action)
  x <- .omicsbag_read_tabular_data(memberships, format, json_key, "pathway memberships")
  .require_prior_columns(x, c(feature_col, set_col), "pathway memberships")
  memberships2 <- data.frame(
    gene = as.character(x[[feature_col]]), set = as.character(x[[set_col]]),
    stringsAsFactors = FALSE
  )
  if (anyNA(memberships2$gene) || any(!nzchar(memberships2$gene)) ||
      anyNA(memberships2$set) || any(!nzchar(memberships2$set))) {
    stop("Pathway feature and set identifiers must be non-empty.", call. = FALSE)
  }
  padog <- .padog_gene_specificity_scores(memberships2)
  ids <- .align_canonical_ids(feature_names, feature_ids, "feature_ids",
                              duplicate_canonical_action = duplicate_canonical_action)
  score <- stats::setNames(as.numeric(padog$score[ids]), feature_names)
  score[!is.finite(score)] <- NA_real_
  result <- bounded_prior_weights(score, feature_names, strength, lower, upper, TRUE)
  mapped <- ids %in% names(padog$score)
  if (!any(mapped)) stop("No feature IDs overlap the pathway source.", call. = FALSE)
  result$mapping <- data.frame(
    feature = feature_names, feature_id = unname(ids),
    pathway_memberships = ifelse(mapped, as.integer(padog$frequency[ids]), 0L),
    score = unname(result$scores), weight = unname(result$weights),
    stringsAsFactors = FALSE
  )
  result$report$source <- "custom_pathway"
  result$report$score_method <- "padog_gene_frequency_specificity"
  result$report$reference <- "Tarca_2012_PADOG_gene_frequency_component"
  result$report$id_mapped <- sum(mapped)
  result$report$id_coverage <- mean(mapped)
  result$report$evidence_mapped <- sum(mapped & is.finite(score))
  result$report$evidence_coverage <- mean(mapped & is.finite(score))
  result$report$pathways <- length(unique(memberships2$set))
  if (return_report) return(result)
  w <- result$weights; attr(w, "prior_report") <- result$report; w
}

#' Build a prior from quantitative regulatory edge scores
#'
#' @param feature_names Model feature names (typically regulators).
#' @param regulatory_scores data.frame or supported table path with regulator, target,
#'   and score columns.
#' @param feature_ids Optional regulator IDs aligned to feature_names.
#' @param regulator_col,target_col,score_col Column names.
#' @param score_direction Whether higher, lower, or absolute raw values indicate stronger evidence.
#' @param format,json_key Input storage options.
#' @param strength,lower,upper Bounded-prior parameters.
#' @param return_report Return diagnostics.
#' @param duplicate_canonical_action How duplicated aligned biological IDs are handled.
#' @noRd
get_regulatory_score_prior <- function(
    feature_names, regulatory_scores, feature_ids = NULL,
    regulator_col = "regulator_id", target_col = "target_id", score_col = "score",
    score_direction = c("higher", "lower", "absolute"),
    format = "auto", json_key = NULL,
    strength = 0.5, lower = 0.5, upper = 2, return_report = FALSE,
    duplicate_canonical_action = c("error", "allow")) {
  score_direction <- match.arg(score_direction)
  duplicate_canonical_action <- match.arg(duplicate_canonical_action)
  x <- .omicsbag_read_tabular_data(regulatory_scores, format, json_key, "quantitative regulatory evidence")
  .require_prior_columns(x, c(regulator_col, target_col, score_col), "quantitative regulatory evidence")
  regulator <- as.character(x[[regulator_col]])
  target <- as.character(x[[target_col]])
  raw <- .omicsbag_validate_score_column(x[[score_col]], "regulatory edge score")
  if (anyNA(regulator) || any(!nzchar(regulator)) || anyNA(target) || any(!nzchar(target))) {
    stop("Regulator and target identifiers must be non-empty.", call. = FALSE)
  }
  oriented <- .omicsbag_orient_scores(raw, score_direction)
  pair_key <- paste(regulator, target, sep = "\r")
  # Duplicate regulator-target records retain the strongest oriented evidence.
  pair_score <- tapply(oriented, pair_key, max)
  pair_parts <- strsplit(names(pair_score), "\r", fixed = TRUE)
  pair_regulator <- vapply(pair_parts, `[`, character(1), 1L)
  regulator_score <- tapply(as.numeric(pair_score), pair_regulator, mean)
  target_count <- table(pair_regulator)
  ids <- .align_canonical_ids(feature_names, feature_ids, "feature_ids",
                              duplicate_canonical_action = duplicate_canonical_action)
  score <- stats::setNames(as.numeric(regulator_score[ids]), feature_names)
  score[!is.finite(score)] <- NA_real_
  result <- bounded_prior_weights(score, feature_names, strength, lower, upper, TRUE)
  mapped <- ids %in% names(regulator_score)
  if (!any(mapped)) stop("No feature IDs overlap the regulatory_score source.", call. = FALSE)
  result$mapping <- data.frame(
    feature = feature_names, feature_id = unname(ids),
    target_count = ifelse(mapped, as.integer(target_count[ids]), 0L),
    score = unname(result$scores), weight = unname(result$weights),
    stringsAsFactors = FALSE
  )
  result$report$source <- "custom_regulatory_score"
  result$report$score_method <- "oriented_edge_score_mean_by_regulator"
  result$report$score_direction <- score_direction
  result$report$duplicate_regulator_target_rows <- sum(duplicated(pair_key))
  result$report$id_mapped <- sum(mapped)
  result$report$id_coverage <- mean(mapped)
  result$report$evidence_mapped <- sum(mapped & is.finite(score))
  result$report$evidence_coverage <- mean(mapped & is.finite(score))
  if (return_report) return(result)
  w <- result$weights; attr(w, "prior_report") <- result$report; w
}

#' Build a prior from user-supplied feature-level scores
#'
#' @param feature_names Model feature names.
#' @param feature_scores data.frame or supported table path.
#' @param feature_ids Optional source IDs aligned to feature_names.
#' @param feature_col,score_col Column names.
#' @param score_direction Whether higher, lower, or absolute raw values indicate stronger evidence.
#' @param duplicate_action How duplicated source feature scores are aggregated.
#' @param format,json_key Input storage options.
#' @param strength,lower,upper Bounded-prior parameters.
#' @param return_report Return diagnostics.
#' @param duplicate_canonical_action How duplicated aligned biological IDs are handled.
#' @noRd
get_feature_score_prior <- function(
    feature_names, feature_scores, feature_ids = NULL,
    feature_col = "feature_id", score_col = "score",
    score_direction = c("higher", "lower", "absolute"),
    duplicate_action = c("mean", "max", "sum", "error"),
    format = "auto", json_key = NULL,
    strength = 0.5, lower = 0.5, upper = 2, return_report = FALSE,
    duplicate_canonical_action = c("error", "allow")) {
  score_direction <- match.arg(score_direction)
  duplicate_action <- match.arg(duplicate_action)
  duplicate_canonical_action <- match.arg(duplicate_canonical_action)
  x <- .omicsbag_read_tabular_data(feature_scores, format, json_key, "feature scores")
  .require_prior_columns(x, c(feature_col, score_col), "feature scores")
  id <- as.character(x[[feature_col]])
  raw <- .omicsbag_validate_score_column(x[[score_col]], "feature score")
  if (anyNA(id) || any(!nzchar(id))) stop("Feature-score IDs must be non-empty.", call. = FALSE)
  oriented <- .omicsbag_orient_scores(raw, score_direction)
  duplicated_ids <- unique(id[duplicated(id)])
  if (length(duplicated_ids)) {
    if (duplicate_action == "error") {
      stop("Duplicated feature-score IDs detected: ",
           paste(utils::head(duplicated_ids, 10L), collapse = ", "), ".", call. = FALSE)
    }
    f <- switch(duplicate_action, mean = mean, max = max, sum = sum)
    source_score <- vapply(split(oriented, id), f, numeric(1))
  } else source_score <- stats::setNames(oriented, id)
  ids <- .align_canonical_ids(feature_names, feature_ids, "feature_ids",
                              duplicate_canonical_action = duplicate_canonical_action)
  score <- stats::setNames(as.numeric(source_score[ids]), feature_names)
  score[!is.finite(score)] <- NA_real_
  result <- bounded_prior_weights(score, feature_names, strength, lower, upper, TRUE)
  mapped <- ids %in% names(source_score)
  if (!any(mapped)) stop("No feature IDs overlap the feature-score source.", call. = FALSE)
  result$mapping <- data.frame(
    feature = feature_names, feature_id = unname(ids),
    score = unname(result$scores), weight = unname(result$weights),
    stringsAsFactors = FALSE
  )
  result$report$source <- "custom_feature_score"
  result$report$score_method <- "user_feature_score_bounded_rank_transform"
  result$report$score_direction <- score_direction
  result$report$duplicate_source_ids <- length(duplicated_ids)
  result$report$id_mapped <- sum(mapped)
  result$report$id_coverage <- mean(mapped)
  result$report$evidence_mapped <- sum(mapped & is.finite(score))
  result$report$evidence_coverage <- mean(mapped & is.finite(score))
  if (return_report) return(result)
  w <- result$weights; attr(w, "prior_report") <- result$report; w
}
