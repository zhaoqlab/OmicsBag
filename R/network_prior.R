.resolve_hetionet_tsv <- function(hetionet_dir, nodes_file = NULL,
                                  edges_file = NULL) {
  if (!dir.exists(hetionet_dir)) stop("hetionet_dir does not exist.")
  directories <- c(
    hetionet_dir,
    file.path(hetionet_dir, "hetnet", "tsv"),
    file.path(hetionet_dir, "dhimmel-hetionet-4933ca1", "hetnet", "tsv")
  )
  resolve_one <- function(file_name, default_names, label) {
    if (!is.null(file_name)) {
      if (!is.character(file_name) || length(file_name) != 1L ||
          is.na(file_name) || !nzchar(file_name)) {
        stop(label, " file must be NULL or one non-empty path.")
      }
      candidates <- unique(c(file_name, file.path(hetionet_dir, file_name)))
    } else {
      candidates <- unlist(lapply(
        directories, function(directory) file.path(directory, default_names)
      ), use.names = FALSE)
    }
    existing <- unique(candidates[file.exists(candidates)])
    if (!length(existing)) stop("Could not find the ", label, " file.")
    if (is.null(file_name) && length(existing) > 1L) {
      stop(
        "Multiple candidate ", label, " files were found; specify ",
        label, "_file explicitly.", call. = FALSE
      )
    }
    normalizePath(existing[1], mustWork = TRUE)
  }
  list(
    nodes = resolve_one(
      nodes_file,
      c("hetionet-v1.0-nodes.tsv", "hetionet-v1.0-nodes.tsv.gz"),
      "Hetionet node"
    ),
    edges = resolve_one(
      edges_file,
      c("hetionet-v1.0-edges.sif.gz", "hetionet-v1.0-edges.sif"),
      "Hetionet edge"
    )
  )
}

.read_hetionet_edges_filtered <- function(path, keep_metaedges,
                                           chunk_size = 250000L) {
  if (!is.numeric(chunk_size) || length(chunk_size) != 1L ||
      !is.finite(chunk_size) || chunk_size < 1L ||
      chunk_size != as.integer(chunk_size)) {
    stop("chunk_size must be a positive integer.", call. = FALSE)
  }
  chunk_size <- as.integer(chunk_size)
  if (!is.character(keep_metaedges) || anyNA(keep_metaedges) ||
      any(!nzchar(keep_metaedges))) {
    stop("keep_metaedges must contain non-empty character values.", call. = FALSE)
  }
  keep_metaedges <- unique(keep_metaedges)
  connection <- if (grepl("\\.gz$", path, ignore.case = TRUE)) {
    gzfile(path, "rt")
  } else {
    file(path, "rt")
  }
  on.exit(close(connection), add = TRUE)
  header_line <- readLines(connection, n = 1L, warn = FALSE)
  if (length(header_line) != 1L || !nzchar(header_line)) {
    stop("Hetionet edge file has no readable header.", call. = FALSE)
  }
  header <- strsplit(header_line, "\t", fixed = TRUE)[[1L]]
  required <- c("source", "metaedge", "target")
  if (!all(required %in% header)) {
    stop("Unrecognized Hetionet edge-file format; expected source/metaedge/target columns.",
         call. = FALSE)
  }
  column_index <- match(required, header)
  selected_chunks <- list()
  available_metaedges <- character()
  parsed_edges <- 0L
  selected_edges <- 0L
  chunk_id <- 0L
  repeat {
    lines <- readLines(connection, n = chunk_size, warn = FALSE)
    if (!length(lines)) break
    chunk <- utils::read.table(
      text = lines, header = FALSE, sep = "\t", quote = "",
      comment.char = "", stringsAsFactors = FALSE, check.names = FALSE,
      fill = FALSE
    )
    if (ncol(chunk) < max(column_index)) {
      stop("Malformed Hetionet edge row encountered while streaming.",
           call. = FALSE)
    }
    chunk <- chunk[, column_index, drop = FALSE]
    names(chunk) <- required
    if (anyNA(chunk$source) || any(chunk$source == "") ||
        anyNA(chunk$metaedge) || any(chunk$metaedge == "") ||
        anyNA(chunk$target) || any(chunk$target == "")) {
      stop("Hetionet edge identifiers/metaedges must be non-missing and non-empty.",
           call. = FALSE)
    }
    parsed_edges <- parsed_edges + nrow(chunk)
    available_metaedges <- union(available_metaedges, unique(chunk$metaedge))
    keep <- chunk$metaedge %in% keep_metaedges
    if (any(keep)) {
      chunk_id <- chunk_id + 1L
      selected_chunks[[chunk_id]] <- chunk[keep, , drop = FALSE]
      selected_edges <- selected_edges + sum(keep)
    }
    if (length(lines) < chunk_size) break
  }
  if (parsed_edges < 1L) {
    stop("Hetionet edge file contains no data rows.", call. = FALSE)
  }
  edges <- if (length(selected_chunks)) {
    do.call(rbind, selected_chunks)
  } else {
    data.frame(source = character(), metaedge = character(),
               target = character(), stringsAsFactors = FALSE)
  }
  rownames(edges) <- NULL
  list(
    edges = edges,
    available_metaedges = available_metaedges,
    parsed_edges = as.integer(parsed_edges),
    selected_edges = as.integer(selected_edges),
    chunk_size = chunk_size
  )
}

.align_feature_ids <- function(feature_names, feature_ids,
                               feature_id_pattern = NULL,
                               duplicate_canonical_action = c("error", "allow")) {
  .align_canonical_ids(
    feature_names = feature_names,
    feature_ids = feature_ids,
    label = "feature_ids",
    feature_id_pattern = feature_id_pattern,
    duplicate_canonical_action = match.arg(duplicate_canonical_action)
  )
}

.attach_duplicate_mapping_report <- function(result, ids, action) {
  duplicate_count <- attr(ids, "duplicate_canonical_count")
  if (is.null(duplicate_count)) duplicate_count <- 0L
  duplicate_ids <- unique(unname(ids)[duplicated(unname(ids))])
  result$report$duplicate_canonical_action <- action
  result$report$duplicate_canonical_count <- as.integer(length(duplicate_ids))
  result$report$duplicate_canonical_extra_count <- as.integer(duplicate_count)
  result$report$duplicate_canonical_feature_count <- as.integer(
    sum(unname(ids) %in% duplicate_ids)
  )
  result
}

.check_prior_coverage <- function(mapped, source, min_coverage = 0.05) {
  coverage <- mean(mapped)
  if (!is.finite(coverage) || coverage == 0) {
    stop(source, " prior mapped none of the requested features. Check identifier type and feature_ids.")
  }
  if (coverage < min_coverage) {
    warning(source, " prior ID coverage is ", formatC(100 * coverage, format = "f", digits = 1),
            "%. Check identifier type and feature_ids.", call. = FALSE)
  }
  invisible(coverage)
}

.snapshot_metadata <- function(path, version = NULL, audit_path = FALSE) {
  if (!is.logical(audit_path) || length(audit_path) != 1L || is.na(audit_path)) {
    stop("audit_path must be TRUE or FALSE.", call. = FALSE)
  }
  path <- normalizePath(path, winslash = "/", mustWork = TRUE)
  info <- file.info(path)
  has_digest <- requireNamespace("digest", quietly = TRUE)
  checksum <- if (has_digest) {
    tryCatch(
      digest::digest(path, algo = "sha256", file = TRUE, serialize = FALSE),
      error = function(e) NA_character_
    )
  } else NA_character_
  algorithm <- if (has_digest && is.character(checksum) &&
                   length(checksum) == 1L && !is.na(checksum)) {
    "sha256"
  } else if (has_digest) {
    "unavailable_digest_error"
  } else "unavailable_digest_not_installed"
  if (is.null(version) || !length(version) || is.na(version) || !nzchar(version)) {
    version <- if (identical(algorithm, "sha256")) {
      paste0(algorithm, "-", substr(checksum, 1L, 16L))
    } else {
      "unversioned_checksum_unavailable"
    }
  }
  data.frame(
    path = if (isTRUE(audit_path)) path else NA_character_,
    basename = basename(path),
    size_bytes = unname(info$size),
    modified = format(info$mtime, tz = "UTC", usetz = TRUE),
    checksum = unname(checksum),
    checksum_algorithm = algorithm,
    version = as.character(version),
    stringsAsFactors = FALSE
  )
}

.attach_snapshot_metadata <- function(report, prefix, path, version = NULL,
                                      audit_path = FALSE) {
  metadata <- .snapshot_metadata(path, version, audit_path = audit_path)
  if (isTRUE(audit_path)) report[[paste0(prefix, "_path")]] <- metadata$path
  report[[paste0(prefix, "_basename")]] <- metadata$basename
  report[[paste0(prefix, "_size_bytes")]] <- metadata$size_bytes
  report[[paste0(prefix, "_modified")]] <- metadata$modified
  report[[paste0(prefix, "_checksum")]] <- metadata$checksum
  report[[paste0(prefix, "_checksum_algorithm")]] <- metadata$checksum_algorithm
  report[[paste0(prefix, "_version")]] <- metadata$version
  report
}


.dwpc_path_degree_product <- function(endpoint_degrees, damping = 0.4) {
  if (!is.numeric(endpoint_degrees) || !length(endpoint_degrees) ||
      any(!is.finite(endpoint_degrees)) || any(endpoint_degrees <= 0)) {
    stop("endpoint_degrees must contain finite positive values.", call. = FALSE)
  }
  if (!is.numeric(damping) || length(damping) != 1L ||
      !is.finite(damping) || damping < 0) {
    stop("damping must be one finite non-negative number.", call. = FALSE)
  }
  exp(-damping * sum(log(endpoint_degrees)))
}

.targetscan_context_repression <- function(context_score) {
  if (!is.numeric(context_score) || any(!is.finite(context_score))) {
    stop("context_score must contain finite numeric values.", call. = FALSE)
  }
  pmax(0, 1 - 2^context_score)
}

#' Build disease-specific feature priors from a local Hetionet v1.0 snapshot
#'
#' Hetionet is used only when an explicit disease node is supplied. DWPC is
#' used as a source--target metapath connectivity statistic. This
#' implementation computes degree-weighted path counts (DWPCs)
#' for direct Disease--Gene relations and two-edge Disease--Gene--Gene metapaths.
#' Every path receives the published path-degree product using metaedge-specific
#' endpoint degrees and a damping exponent (default 0.4).  Per-metapath DWPCs
#' are mean-scaled and asinh transformed before equal averaging; this last
#' combination step is an outcome-independent OmicsBag adaptation because the
#' original Hetionet work learned metapath coefficients in a supervised model.
#'
#' @param feature_names Feature names required by the model.
#' @param hetionet_dir Directory containing the Hetionet v1.0 repository or its
#'   \code{hetnet/tsv} directory.
#' @param feature_ids Optional HGNC symbols or Hetionet Gene node IDs aligned to
#'   \code{feature_names}.
#' @param feature_id_pattern Optional prefix-removal regex used when
#'   \code{feature_ids} is NULL.
#' @param disease_id Exact Hetionet Disease node ID. Required.
#' @param direct_metaedges Disease--Gene metaedges used as first steps.
#' @param gene_metaedges Gene--Gene metaedges allowed as second steps.
#' @param dwpc_damping Non-negative DWPC damping exponent. Default 0.4 follows
#'   the original Hetionet/Rephetio optimization.
#' @param strength,lower,upper Prior construction parameters.
#' @param return_report Return mapping and DWPC diagnostics instead of only weights.
#' @param nodes_file,edges_file Optional explicit Hetionet node and edge paths.
#' @param chunk_size Number of edge rows parsed per streaming chunk.
#' @param duplicate_canonical_action How duplicate canonical feature IDs are handled.
#' @param audit_path Whether diagnostics may include absolute local snapshot paths.
#' @references Himmelstein DS, Baranzini SE. Heterogeneous Network Edge
#'   Prediction: A Data Integration Approach to Prioritize Disease-Associated
#'   Genes. PLoS Comput Biol. 2015;11:e1004259. Himmelstein DS et al. Systematic
#'   integration of biomedical knowledge prioritizes drugs for repurposing.
#'   eLife. 2017;6:e26726.
#' @noRd
get_hetionet_prior <- function(
    feature_names,
    hetionet_dir,
    feature_ids = NULL,
    feature_id_pattern = "^.*::",
    disease_id,
    direct_metaedges = c("DaG", "DdG", "DuG"),
    gene_metaedges = c("GiG", "GcG"),
    dwpc_damping = 0.4,
    strength = 0.5,
    lower = 0.5,
    upper = 2,
    return_report = FALSE,
    nodes_file = NULL,
    edges_file = NULL,
    chunk_size = 250000L,
    duplicate_canonical_action = c("error", "allow"),
    audit_path = FALSE) {
  duplicate_canonical_action <- match.arg(duplicate_canonical_action)
  if (!is.character(feature_names) || !length(feature_names) ||
      anyNA(feature_names) || any(feature_names == "") || anyDuplicated(feature_names)) {
    stop("feature_names must contain unique, non-empty names.")
  }
  if (missing(disease_id) || is.null(disease_id) || !is.character(disease_id) ||
      length(disease_id) != 1L || is.na(disease_id) || !nzchar(disease_id)) {
    stop("disease_id is required for Hetionet DWPC prior.", call. = FALSE)
  }
  if (!is.numeric(dwpc_damping) || length(dwpc_damping) != 1L ||
      !is.finite(dwpc_damping) || dwpc_damping < 0) {
    stop("dwpc_damping must be one finite non-negative number.", call. = FALSE)
  }
  validate_metaedge_vector <- function(x, label) {
    if (!is.character(x) || !length(x) || anyNA(x) || any(!nzchar(x)) || anyDuplicated(x)) {
      stop(label, " must contain unique, non-empty metaedge names.", call. = FALSE)
    }
    x
  }
  direct_metaedges <- validate_metaedge_vector(direct_metaedges, "direct_metaedges")
  gene_metaedges <- validate_metaedge_vector(gene_metaedges, "gene_metaedges")

  files <- .resolve_hetionet_tsv(hetionet_dir, nodes_file, edges_file)
  nodes <- utils::read.delim(files$nodes, stringsAsFactors = FALSE, check.names = FALSE)
  if (!nrow(nodes) || !all(c("id", "name", "kind") %in% names(nodes))) {
    stop("Unrecognized or empty Hetionet node-file format.")
  }
  if (!disease_id %in% nodes$id[nodes$kind == "Disease"]) {
    stop("disease_id is not a Disease node in this Hetionet snapshot.")
  }
  requested <- unique(c(direct_metaedges, gene_metaedges))
  edge_data <- .read_hetionet_edges_filtered(
    files$edges, requested, chunk_size = chunk_size
  )
  edges <- edge_data$edges
  available <- edge_data$available_metaedges
  missing_direct <- setdiff(direct_metaedges, available)
  missing_gene <- setdiff(gene_metaedges, available)
  if (length(missing_direct)) {
    warning("Hetionet direct metaedge(s) absent and skipped: ",
            paste(missing_direct, collapse = ", "), call. = FALSE)
  }
  if (length(missing_gene)) {
    warning("Hetionet gene metaedge(s) absent and skipped: ",
            paste(missing_gene, collapse = ", "), call. = FALSE)
  }
  direct_metaedges <- intersect(direct_metaedges, available)
  gene_metaedges <- intersect(gene_metaedges, available)
  if (!length(direct_metaedges)) {
    stop("No requested disease-gene metaedges are present in the Hetionet snapshot.",
         call. = FALSE)
  }

  genes <- nodes[nodes$kind == "Gene", c("id", "name")]
  symbol_groups <- split(genes$id, genes$name)
  ambiguous_symbols <- names(symbol_groups)[vapply(
    symbol_groups, function(x) length(unique(x)) > 1L, logical(1)
  )]
  symbol_to_node <- vapply(symbol_groups, function(x) {
    x <- unique(x); if (length(x) == 1L) x else NA_character_
  }, character(1))
  ids <- .align_feature_ids(
    feature_names, feature_ids, feature_id_pattern, duplicate_canonical_action
  )
  direct_node <- ids %in% genes$id
  requested_ambiguous <- intersect(ids[!direct_node], ambiguous_symbols)
  if (length(requested_ambiguous)) {
    stop("Ambiguous Hetionet symbol mapping for: ",
         paste(requested_ambiguous, collapse = ", "),
         ". Supply explicit Hetionet Gene node IDs.")
  }
  feature_nodes <- unname(symbol_to_node[ids])
  feature_nodes[direct_node] <- ids[direct_node]
  mapped <- !is.na(feature_nodes)
  .check_prior_coverage(mapped, "Hetionet")

  relation_degree <- function(current) {
    list(
      source = table(current$source),
      target = table(current$target)
    )
  }
  degree_by_relation <- lapply(requested, function(relation) {
    relation_degree(edges[edges$metaedge == relation, , drop = FALSE])
  })
  names(degree_by_relation) <- requested
  endpoint_degree <- function(relation, node, side) {
    deg <- degree_by_relation[[relation]][[side]][node]
    value <- as.numeric(deg)
    ifelse(is.na(value), 0, value)
  }

  all_gene_nodes <- genes$id
  metapath_scores <- list()
  metapath_counts <- integer()

  for (direct_relation in direct_metaedges) {
    current <- edges[edges$metaedge == direct_relation, , drop = FALSE]
    current <- current[
      current$source == disease_id | current$target == disease_id,
      , drop = FALSE
    ]
    if (!nrow(current)) next
    is_source_disease <- current$source == disease_id
    direct_gene <- ifelse(is_source_disease, current$target, current$source)
    keep_gene <- direct_gene %in% all_gene_nodes
    current <- current[keep_gene, , drop = FALSE]
    is_source_disease <- is_source_disease[keep_gene]
    direct_gene <- direct_gene[keep_gene]
    if (!nrow(current)) next

    disease_degree <- ifelse(
      is_source_disease,
      endpoint_degree(direct_relation, disease_id, "source"),
      endpoint_degree(direct_relation, disease_id, "target")
    )
    direct_gene_degree <- ifelse(
      is_source_disease,
      endpoint_degree(direct_relation, direct_gene, "target"),
      endpoint_degree(direct_relation, direct_gene, "source")
    )
    direct_pdp <- vapply(seq_along(disease_degree), function(i) {
      .dwpc_path_degree_product(
        c(disease_degree[i], direct_gene_degree[i]), dwpc_damping
      )
    }, numeric(1))
    direct_dwpc <- tapply(direct_pdp, direct_gene, sum)
    direct_vec <- stats::setNames(rep(0, length(all_gene_nodes)), all_gene_nodes)
    direct_vec[names(direct_dwpc)] <- direct_dwpc
    metapath_scores[[direct_relation]] <- direct_vec
    metapath_counts[direct_relation] <- nrow(current)

    for (gene_relation in gene_metaedges) {
      gene_edges <- edges[
        edges$metaedge == gene_relation &
          startsWith(edges$source, "Gene::") &
          startsWith(edges$target, "Gene::") &
          edges$source != edges$target,
        , drop = FALSE
      ]
      if (!nrow(gene_edges)) next
      relation_deg <- degree_by_relation[[gene_relation]]
      adjacency <- data.frame(
        node = c(gene_edges$source, gene_edges$target),
        neighbor = c(gene_edges$target, gene_edges$source),
        node_degree = c(
          as.numeric(relation_deg$source[gene_edges$source]),
          as.numeric(relation_deg$target[gene_edges$target])
        ),
        neighbor_degree = c(
          as.numeric(relation_deg$target[gene_edges$target]),
          as.numeric(relation_deg$source[gene_edges$source])
        ),
        stringsAsFactors = FALSE
      )
      adjacency_split <- split(seq_len(nrow(adjacency)), adjacency$node)
      path_target <- character()
      path_weight <- numeric()
      path_count <- 0L
      for (i in seq_len(nrow(current))) {
        seed_gene <- direct_gene[i]
        idx <- adjacency_split[[seed_gene]]
        if (is.null(idx) || !length(idx)) next
        a <- adjacency[idx, , drop = FALSE]
        valid <- is.finite(a$node_degree) & a$node_degree > 0 &
          is.finite(a$neighbor_degree) & a$neighbor_degree > 0 &
          a$neighbor != seed_gene
        if (!any(valid)) next
        a <- a[valid, , drop = FALSE]
        pdp <- vapply(seq_len(nrow(a)), function(j) {
          .dwpc_path_degree_product(
            c(
              disease_degree[i], direct_gene_degree[i],
              a$node_degree[j], a$neighbor_degree[j]
            ),
            dwpc_damping
          )
        }, numeric(1))
        good <- is.finite(pdp) & pdp > 0
        if (!any(good)) next
        path_target <- c(path_target, a$neighbor[good])
        path_weight <- c(path_weight, pdp[good])
        path_count <- path_count + sum(good)
      }
      if (!length(path_weight)) next
      dwpc <- tapply(path_weight, path_target, sum)
      vec <- stats::setNames(rep(0, length(all_gene_nodes)), all_gene_nodes)
      vec[names(dwpc)] <- dwpc
      metapath_name <- paste0(direct_relation, ">", gene_relation)
      metapath_scores[[metapath_name]] <- vec
      metapath_counts[metapath_name] <- path_count
    }
  }

  if (!length(metapath_scores)) {
    stop("Hetionet disease node has no retained disease-to-gene DWPC paths.",
         call. = FALSE)
  }
  transformed <- lapply(metapath_scores, function(x) {
    mean_dwpc <- mean(x)
    if (!is.finite(mean_dwpc) || mean_dwpc <= 0) return(rep(0, length(x)))
    asinh(x / mean_dwpc)
  })
  transformed_matrix <- do.call(cbind, transformed)
  if (is.null(dim(transformed_matrix))) {
    transformed_matrix <- matrix(transformed_matrix, ncol = 1L)
  }
  rownames(transformed_matrix) <- all_gene_nodes
  node_scores <- rowMeans(transformed_matrix)
  names(node_scores) <- all_gene_nodes
  feature_scores <- stats::setNames(rep(NA_real_, length(feature_names)), feature_names)
  feature_scores[mapped] <- node_scores[feature_nodes[mapped]]
  feature_scores[mapped & feature_scores <= 0] <- NA_real_
  result <- bounded_prior_weights(
    feature_scores, feature_names, strength, lower, upper, TRUE
  )
  result <- .attach_duplicate_mapping_report(result, ids, duplicate_canonical_action)
  supported <- mapped & is.finite(feature_scores) & feature_scores > 0
  result$mapping <- data.frame(
    feature = feature_names,
    feature_id = unname(ids),
    hetionet_gene = feature_nodes,
    id_mapped = mapped,
    network_supported = supported,
    dwpc_score = ifelse(mapped, node_scores[feature_nodes], NA_real_),
    score = unname(result$scores),
    weight = unname(result$weights),
    stringsAsFactors = FALSE
  )
  result$report$source <- "Hetionet"
  result$report$mode <- "disease_dwpc"
  result$report$disease_id <- disease_id
  result$report$score_method <- "DWPC_equal_metapath_mean_after_mean_scale_asinh"
  result$report$dwpc_damping <- dwpc_damping
  result$report$direct_metaedges <- paste(direct_metaedges, collapse = ",")
  result$report$gene_metaedges <- paste(gene_metaedges, collapse = ",")
  result$report$retained_metapaths <- paste(names(metapath_scores), collapse = ",")
  result$report$retained_metapath_count <- length(metapath_scores)
  result$report$path_instances <- sum(metapath_counts)
  result$report$reference <- "Himmelstein_Baranzini_2015_DWPC;Himmelstein_2017_Rephetio"
  result$report$id_mapped <- sum(mapped)
  result$report$id_coverage <- mean(mapped)
  result$report$evidence_mapped <- sum(supported)
  result$report$evidence_coverage <- mean(supported)
  result$report$network_supported_features <- sum(supported)
  result$report$network_support_coverage <- mean(supported)
  result$report$parsed_edges <- edge_data$parsed_edges
  result$report$selected_edges <- edge_data$selected_edges
  result$report$edge_chunk_size <- edge_data$chunk_size
  result$report <- .attach_snapshot_metadata(
    result$report, "nodes_snapshot", files$nodes, audit_path = audit_path
  )
  result$report <- .attach_snapshot_metadata(
    result$report, "edges_snapshot", files$edges, audit_path = audit_path
  )
  if (return_report) return(result)
  weights <- result$weights
  attr(weights, "prior_report") <- result$report
  weights
}

.find_snapshot_file <- function(snapshot_dir, pattern, label) {
  if (!dir.exists(snapshot_dir)) {
    stop("snapshot_dir does not exist: ", snapshot_dir, call. = FALSE)
  }
  files <- sort(list.files(snapshot_dir, pattern = pattern, full.names = TRUE))
  if (length(files)) {
    info <- file.info(files)
    files <- files[!is.na(info$isdir) & !info$isdir]
  }
  if (!length(files)) {
    stop(
      "Could not find a ", label, " file in snapshot_dir matching pattern: ",
      pattern, call. = FALSE
    )
  }
  if (length(files) > 1L) {
    stop(
      "Multiple ", label, " files match automatic discovery: ",
      paste(basename(files), collapse = ", "),
      ". Specify the corresponding file argument explicitly.",
      call. = FALSE
    )
  }
  normalizePath(files[[1L]], winslash = "/", mustWork = TRUE)
}

.resolve_snapshot_file <- function(snapshot_dir, file_name, pattern, label) {
  if (is.null(file_name)) {
    return(.find_snapshot_file(snapshot_dir, pattern, label))
  }
  if (!is.character(file_name) || length(file_name) != 1L ||
      is.na(file_name) || !nzchar(file_name)) {
    stop(label, " file must be NULL or one non-empty path.", call. = FALSE)
  }
  candidate <- if (file.exists(file_name)) file_name else
    file.path(snapshot_dir, file_name)
  if (!file.exists(candidate)) {
    stop(label, " file does not exist: ", candidate, call. = FALSE)
  }
  info <- file.info(candidate)
  if (is.na(info$isdir) || isTRUE(info$isdir)) {
    stop(label, " path must refer to a file, not a directory: ", candidate,
         call. = FALSE)
  }
  normalizePath(candidate, winslash = "/", mustWork = TRUE)
}

#' Build a bounded prior from a versioned STRING snapshot
#'
#' Streams a species-specific STRING links file and computes the published
#' generalized weighted-degree centrality of Opsahl et al. (2010), using STRING
#' combined_score/1000 as edge strength.  With the default alpha=0.5, interaction
#' count and confidence contribute equally on the multiplicative scale.
#' Thresholds 400, 700, and 900 form a compact recommended sensitivity grid;
#' they should not all be tuned against the same outcome without nested
#' validation.
#'
#' @param feature_names Feature names required by the model.
#' @param snapshot_dir Directory containing species-specific STRING
#'   `protein.links` and `protein.info` files from one database version.
#' @param feature_ids Optional gene symbols aligned to `feature_names`.
#' @param feature_id_pattern Optional convenience regex used when feature_ids is NULL; explicit feature_ids is preferred for integrated multi-omics data.
#' @param duplicate_canonical_action How to handle multiple assay features
#'   mapping to one canonical biological ID; the internal interaction scorer is
#'   selected automatically from the declared evidence type.
#' @param links_file,info_file Optional explicit STRING snapshot file paths or
#'   file names relative to \code{snapshot_dir}. Automatic discovery is used
#'   only when the corresponding argument is \code{NULL}.
#' @param score_threshold Minimum STRING combined score on the 0--1000 scale.
#' @param chunk_size Number of compressed-link rows parsed per chunk.
#' @param centrality_alpha Non-negative Opsahl weighted-centrality parameter.
#'   Default 0.5 balances interaction count and confidence.
#' @param audit_path Whether diagnostic metadata may include absolute local snapshot paths. Default FALSE.
#' @param strength Non-negative strength for bounded prior construction.
#' @param lower,upper Final prior-weight bounds satisfying \code{0 < lower < 1 < upper}.
#' @param return_report Return mapping and snapshot diagnostics instead of only weights.
#'
#' @return A named prior vector, or diagnostics when
#'   `return_report = TRUE`.
#' @noRd
get_string_snapshot_prior <- function(
    feature_names,
    snapshot_dir,
    feature_ids = NULL,
    feature_id_pattern = "^.*::",
    links_file = NULL,
    info_file = NULL,
    score_threshold = 700,
    chunk_size = 250000L,
    centrality_alpha = 0.5,
    strength = 0.5,
    lower = 0.5,
    upper = 2,
    return_report = FALSE,
    duplicate_canonical_action = c("error", "allow"),
    audit_path = FALSE) {
  if (!dir.exists(snapshot_dir)) stop("snapshot_dir does not exist.")
  duplicate_canonical_action <- match.arg(duplicate_canonical_action)
  if (!is.numeric(centrality_alpha) || length(centrality_alpha) != 1L ||
      !is.finite(centrality_alpha) || centrality_alpha < 0) {
    stop("centrality_alpha must be one finite non-negative number.", call. = FALSE)
  }
  if (!is.numeric(score_threshold) || length(score_threshold) != 1L ||
      !is.finite(score_threshold) || score_threshold < 0 ||
      score_threshold > 1000) {
    stop("score_threshold must be between zero and 1000.")
  }
  if (!is.numeric(chunk_size) || length(chunk_size) != 1L ||
      !is.finite(chunk_size) || chunk_size != as.integer(chunk_size) ||
      chunk_size < 1L) {
    stop("chunk_size must be a positive integer.")
  }
  chunk_size <- as.integer(chunk_size)
  info_file <- .resolve_snapshot_file(
    snapshot_dir, info_file,
    "protein\\.info.*\\.txt(\\.gz)?$", "STRING protein.info"
  )
  links_file <- .resolve_snapshot_file(
    snapshot_dir, links_file,
    "^[0-9]+\\.protein\\.links\\.v[0-9.]+\\.txt(\\.gz)?$", "STRING protein.links"
  )
  info_connection <- if (grepl("\\.gz$", info_file)) {
    gzfile(info_file, "rt")
  } else {
    file(info_file, "rt")
  }
  on.exit(close(info_connection), add = TRUE)
  info <- utils::read.delim(
    info_connection, stringsAsFactors = FALSE, check.names = FALSE
  )
  if (ncol(info) < 2L ||
      !all(c("#string_protein_id", "preferred_name") %in% names(info))) {
    stop("Unrecognized STRING protein.info format.")
  }
  ids <- .align_feature_ids(feature_names, feature_ids, feature_id_pattern,
                            duplicate_canonical_action)
  symbol_groups <- split(info[["#string_protein_id"]], info$preferred_name)
  ambiguous_symbols <- names(symbol_groups)[vapply(
    symbol_groups, function(x) length(unique(x)) > 1L, logical(1)
  )]
  symbol_to_node <- vapply(symbol_groups, function(x) {
    x <- unique(x); if (length(x) == 1L) x else NA_character_
  }, character(1))
  direct_node <- ids %in% info[["#string_protein_id"]]
  requested_ambiguous <- intersect(unname(ids[!direct_node]), ambiguous_symbols)
  if (length(requested_ambiguous)) stop("Ambiguous STRING symbol mapping for: ", paste(requested_ambiguous, collapse = ", "), ". Supply explicit STRING protein IDs.")
  feature_nodes <- unname(symbol_to_node[ids])
  feature_nodes[direct_node] <- ids[direct_node]
  target_nodes <- unique(feature_nodes[!is.na(feature_nodes)])
  degree <- stats::setNames(integer(length(target_nodes)), target_nodes)
  weighted_degree <- stats::setNames(numeric(length(target_nodes)), target_nodes)
  parsed_links <- 0L
  retained_links <- 0L

  links_connection <- if (grepl("\\.gz$", links_file)) {
    gzfile(links_file, "rt")
  } else {
    file(links_file, "rt")
  }
  on.exit(close(links_connection), add = TRUE)
  header_raw <- readLines(links_connection, n = 1L)
  header <- if (length(header_raw)) strsplit(trimws(header_raw), "\\s+")[[1]] else character()
  if (length(header) != 3L ||
      !identical(sort(header), sort(c("protein1", "protein2", "combined_score")))) {
    stop("Only the basic three-column STRING protein.links file is supported; do not use protein.links.full.")
  }
  column_index <- match(c("protein1", "protein2", "combined_score"), header)
  repeat {
    lines <- readLines(links_connection, n = chunk_size)
    if (!length(lines)) break
    chunk <- utils::read.table(
      text = lines, header = FALSE, stringsAsFactors = FALSE,
      colClasses = c("character", "character", "numeric"),
      comment.char = "", quote = ""
    )
    chunk <- chunk[, column_index, drop = FALSE]
    names(chunk) <- c("protein1", "protein2", "combined_score")
    parsed_links <- parsed_links + nrow(chunk)
    chunk <- chunk[chunk$combined_score >= score_threshold, , drop = FALSE]
    retained_links <- retained_links + nrow(chunk)
    if (nrow(chunk) && length(target_nodes)) {
      endpoints <- c(chunk$protein1, chunk$protein2)
      confidence <- rep(chunk$combined_score / 1000, 2L)
      index <- match(endpoints, target_nodes)
      keep <- !is.na(index)
      if (any(keep)) {
        degree <- degree + tabulate(index[keep], nbins = length(target_nodes))
        totals <- rowsum(confidence[keep], index[keep], reorder = FALSE)
        total_index <- as.integer(rownames(totals))
        weighted_degree[total_index] <- weighted_degree[total_index] +
          totals[, 1]
      }
    }
    if (length(lines) < chunk_size) break
  }
  k <- pmax(as.numeric(degree), 1)
  node_scores <- k * (weighted_degree / k)^centrality_alpha
  names(node_scores) <- target_nodes
  feature_scores <- stats::setNames(rep(NA_real_, length(feature_names)), feature_names)
  mapped <- !is.na(feature_nodes)
  .check_prior_coverage(mapped, "STRING")
  feature_scores[mapped] <- node_scores[feature_nodes[mapped]]
  # Absence of retained STRING evidence is neutral rather than penalizing.
  feature_scores[mapped & feature_scores == 0] <- NA_real_
  result <- bounded_prior_weights(
    feature_scores, feature_names, strength, lower, upper, TRUE
  )
  result <- .attach_duplicate_mapping_report(result, ids,
                                              duplicate_canonical_action)
  supported <- unname(
    mapped & !is.na(degree[feature_nodes]) & degree[feature_nodes] > 0
  )
  neutralized_zero_evidence <- mapped & !supported
  result$mapping <- data.frame(
    feature = feature_names, feature_id = unname(ids),
    string_node = feature_nodes, id_mapped = mapped,
    network_supported = supported,
    neutralized_zero_evidence = neutralized_zero_evidence,
    degree = ifelse(mapped, degree[feature_nodes], NA_integer_),
    weighted_degree = ifelse(
      mapped, weighted_degree[feature_nodes], NA_real_
    ),
    score = unname(result$scores), weight = unname(result$weights),
    stringsAsFactors = FALSE
  )
  id_mapped <- unname(mapped)
  evidence_mapped <- supported
  result$report$source <- "STRING"
  result$report$info_file <- basename(info_file)
  result$report$links_file <- basename(links_file)
  result$report <- .attach_snapshot_metadata(result$report, "info_snapshot", info_file, audit_path = audit_path)
  result$report <- .attach_snapshot_metadata(result$report, "links_snapshot", links_file, audit_path = audit_path)
  result$report$protein_records <- nrow(info)
  result$report$parsed_links <- parsed_links
  result$report$retained_links <- retained_links
  result$report$retained_link_fraction <- if (parsed_links > 0L) {
    retained_links / parsed_links
  } else {
    NA_real_
  }
  result$report$requested_nodes <- length(target_nodes)
  result$report$network_supported_features <- sum(
    result$mapping$network_supported, na.rm = TRUE
  )
  result$report$network_support_coverage <- mean(
    result$mapping$network_supported, na.rm = TRUE
  )
  result$report$score_threshold <- score_threshold
  result$report$score_method <- "opsahl_generalized_weighted_degree"
  result$report$centrality_alpha <- centrality_alpha
  result$report$reference <- "Opsahl_Agneessens_Skvoretz_2010"
  result$report$id_mapped <- sum(id_mapped)
  result$report$id_coverage <- mean(id_mapped)
  result$report$evidence_mapped <- sum(evidence_mapped)
  result$report$evidence_coverage <- mean(evidence_mapped)
  result$report$neutralized_zero_evidence <- sum(neutralized_zero_evidence)
  if (return_report) return(result)
  weights <- result$weights
  attr(weights, "prior_report") <- result$report
  weights
}

.padog_gene_specificity_scores <- function(memberships) {
  if (!is.data.frame(memberships) || !all(c("gene", "set") %in% names(memberships))) {
    stop("memberships must contain gene and set columns.", call. = FALSE)
  }
  memberships <- unique(memberships[, c("gene", "set"), drop = FALSE])
  if (!nrow(memberships)) stop("Pathway memberships are empty.", call. = FALSE)
  frequency <- table(memberships$gene)
  adjusted_frequency <- frequency
  cap <- NA_real_
  if (!all(frequency == 1L)) {
    # PADOG winsorizes gene frequencies above the 99th percentile before
    # applying its bounded 1--2 specificity weight.  Do this unconditionally
    # when the frequency distribution is non-degenerate; do not add an extra
    # outlier test because that changes the published weighting rule.
    q99 <- as.numeric(stats::quantile(frequency, 0.99, names = FALSE, type = 7))
    adjusted_frequency[adjusted_frequency > q99] <- q99
    cap <- q99
    fmin <- min(adjusted_frequency)
    fmax <- max(adjusted_frequency)
    if (fmax > fmin) {
      score <- 1 + sqrt((fmax - adjusted_frequency) / (fmax - fmin))
    } else {
      score <- stats::setNames(rep(1, length(adjusted_frequency)), names(adjusted_frequency))
    }
  } else {
    score <- stats::setNames(rep(1, length(frequency)), names(frequency))
  }
  list(
    score = score,
    frequency = frequency,
    adjusted_frequency = adjusted_frequency,
    cap_99 = cap,
    memberships = memberships
  )
}

#' Build a bounded prior from a supplied KEGG snapshot
#'
#' Uses the gene-frequency weighting component of PADOG (Tarca et al., 2012).
#' Genes present in fewer pathways receive larger specificity scores, while
#' genes recurring across many pathways are down-weighted.  OmicsBag uses only
#' the published outcome-independent gene-frequency weight, not PADOG's
#' moderated-t pathway test or phenotype permutations.
#'
#' @param feature_names Feature names required by the model.
#' @param snapshot_dir Directory containing `hsa_pathway_links.tsv` and
#'   `hsa_genes.tsv`, or equivalent files for one organism.
#' @param feature_ids Optional Entrez identifiers aligned to `feature_names`.
#' @param feature_id_pattern Optional convenience regex removed from feature names when
#'   `feature_ids` is NULL; set to `NULL` to use feature names literally.
#' @param links_file,genes_file Optional explicit KEGG link and gene-list paths,
#'   or file names relative to \code{snapshot_dir}.
#' @param organism_prefix Optional KEGG organism prefix, such as \code{"hsa"},
#'   used only to resolve unprefixed values supplied in \code{feature_ids}.
#' @param audit_path Whether diagnostic metadata may include absolute local snapshot paths. Default FALSE.
#' @param duplicate_canonical_action How to handle multiple assay features
#'   mapping to one canonical biological ID; the internal interaction scorer is
#'   selected automatically from the declared evidence type.
#' @param strength Non-negative strength for bounded prior construction.
#' @param lower,upper Final prior-weight bounds satisfying \code{0 < lower < 1 < upper}.
#' @param return_report Return mapping and snapshot diagnostics instead of only weights.
#' @references Tarca AL et al. Down-weighting overlapping genes improves gene
#'   set analysis. BMC Bioinformatics. 2012;13:136.
#' @noRd
get_kegg_snapshot_prior <- function(
    feature_names,
    snapshot_dir,
    feature_ids = NULL,
    feature_id_pattern = "^.*::",
    strength = 0.5,
    lower = 0.5,
    upper = 2,
    return_report = FALSE,
    links_file = NULL,
    genes_file = NULL,
    organism_prefix = NULL,
    duplicate_canonical_action = c("error", "allow"),
    audit_path = FALSE) {
  if (!dir.exists(snapshot_dir)) stop("snapshot_dir does not exist.")
  duplicate_canonical_action <- match.arg(duplicate_canonical_action)
  if (!is.null(organism_prefix)) {
    if (!is.character(organism_prefix) || length(organism_prefix) != 1L ||
        is.na(organism_prefix) || !nzchar(organism_prefix)) {
      stop("organism_prefix must be NULL or one non-empty string.")
    }
    organism_prefix <- sub(":$", "", organism_prefix)
  }
  links_file <- .resolve_snapshot_file(
    snapshot_dir, links_file,
    "pathway.*links.*\\.tsv(\\.gz)?$|links.*pathway.*\\.tsv(\\.gz)?$",
    "KEGG gene-pathway links"
  )
  genes_file <- .resolve_snapshot_file(
    snapshot_dir, genes_file,
    "genes.*\\.tsv(\\.gz)?$", "KEGG genes"
  )
  links_raw <- utils::read.delim(
    links_file, header = FALSE, stringsAsFactors = FALSE, fill = TRUE,
    quote = "", comment.char = ""
  )
  genes_raw <- utils::read.delim(
    genes_file, header = FALSE, stringsAsFactors = FALSE,
    fill = TRUE, quote = "", comment.char = ""
  )
  if (ncol(links_raw) < 2L || ncol(genes_raw) < 2L) {
    stop("Unrecognized KEGG snapshot format; both files need at least two columns.")
  }
  links <- data.frame(
    gene = links_raw[[1]], pathway = links_raw[[2]], stringsAsFactors = FALSE
  )
  genes <- data.frame(
    gene = genes_raw[[1]], description = genes_raw[[ncol(genes_raw)]],
    stringsAsFactors = FALSE
  )
  if (!nrow(links) || !nrow(genes)) stop("KEGG snapshot files are empty.")
  if (anyNA(links$gene) || any(links$gene == "") ||
      anyNA(links$pathway) || any(links$pathway == "") ||
      anyNA(genes$gene) || any(genes$gene == "")) {
    stop("KEGG gene and pathway identifiers must be non-missing and non-empty.")
  }
  gene_like <- grepl("^[A-Za-z0-9_.-]+:", links$gene)
  path_like <- grepl("^path:", links$pathway)
  if (mean(gene_like) < 0.9 || mean(path_like) < 0.9) {
    stop("KEGG links file does not appear to use gene-to-pathway orientation.")
  }
  raw_link_count <- nrow(links)
  links <- unique(links)
  padog <- .padog_gene_specificity_scores(
    data.frame(gene = links$gene, set = links$pathway, stringsAsFactors = FALSE)
  )
  gene_scores <- padog$score
  official_symbol <- sub("[,;].*$", "", genes$description)
  official_symbol <- trimws(official_symbol)
  symbol_groups <- split(genes$gene, official_symbol)
  symbol_to_gene <- vapply(symbol_groups, function(x) {
    x <- unique(x); if (length(x) == 1L) x else NA_character_
  }, character(1))
  ambiguous_symbols <- names(symbol_groups)[vapply(
    symbol_groups, function(x) length(unique(x)) > 1L, logical(1)
  )]
  if (is.null(feature_ids)) {
    symbols <- .align_feature_ids(feature_names, NULL, feature_id_pattern,
                                   duplicate_canonical_action)
    requested_ambiguous <- intersect(unname(symbols), ambiguous_symbols)
    if (length(requested_ambiguous)) {
      stop("Ambiguous KEGG symbol mapping for: ",
           paste(requested_ambiguous, collapse = ", "),
           ". Supply explicit feature_ids.")
    }
    feature_genes <- unname(symbol_to_gene[symbols])
    display_ids <- unname(symbols)
  } else {
    aligned_ids <- .align_feature_ids(feature_names, feature_ids,
                                      feature_id_pattern,
                                      duplicate_canonical_action)
    available_genes <- unique(as.character(genes$gene))
    resolve_gene <- function(id) {
      if (is.na(id) || !nzchar(id)) return(NA_character_)
      if (id %in% available_genes) return(id)
      if (grepl(":", id, fixed = TRUE)) {
        explicit_prefix <- sub(":.*$", "", id)
        if (!is.null(organism_prefix) && explicit_prefix != organism_prefix) {
          stop("Explicit KEGG ID '", id,
               "' does not match organism_prefix='", organism_prefix, "'.")
        }
        return(NA_character_)
      }
      if (!is.null(organism_prefix)) {
        candidate <- paste0(organism_prefix, ":", id)
        if (candidate %in% available_genes) return(candidate)
        return(NA_character_)
      }
      matches <- available_genes[sub("^[^:]+:", "", available_genes) == id]
      if (length(matches) > 1L) {
        stop("Ambiguous unprefixed KEGG feature_id '", id,
             "'; supply organism_prefix or fully prefixed IDs.")
      }
      if (length(matches) == 1L) matches else NA_character_
    }
    feature_genes <- vapply(aligned_ids, resolve_gene, character(1))
    unresolved_ids <- aligned_ids[!is.na(aligned_ids) & is.na(feature_genes)]
    if (length(unresolved_ids)) {
      warning(
        "KEGG feature_id(s) not present in this snapshot were treated as unmapped: ",
        paste(utils::head(unresolved_ids, 10L), collapse = ", "),
        if (length(unresolved_ids) > 10L) " ..." else "",
        call. = FALSE
      )
    }
    names(feature_genes) <- NULL
    display_ids <- unname(aligned_ids)
  }
  ids <- if (is.null(feature_ids)) symbols else aligned_ids
  feature_scores <- stats::setNames(rep(NA_real_, length(feature_names)), feature_names)
  mapped <- feature_genes %in% genes$gene
  .check_prior_coverage(mapped, "KEGG")
  linked <- feature_genes %in% names(gene_scores)
  feature_scores[linked] <- as.numeric(gene_scores[feature_genes[linked]])
  result <- bounded_prior_weights(
    feature_scores, feature_names, strength, lower, upper, TRUE
  )
  result <- .attach_duplicate_mapping_report(result, ids, duplicate_canonical_action)
  membership_count <- table(links$gene)
  adjusted_count <- padog$adjusted_frequency
  result$mapping <- data.frame(
    feature = feature_names,
    feature_id = display_ids,
    kegg_gene = feature_genes,
    id_mapped = mapped,
    network_supported = unname(linked),
    pathway_memberships = ifelse(linked, as.integer(membership_count[feature_genes]), 0L),
    padog_frequency = ifelse(linked, as.numeric(adjusted_count[feature_genes]), NA_real_),
    score = unname(result$scores),
    weight = unname(result$weights),
    stringsAsFactors = FALSE
  )
  result$report$source <- "KEGG"
  result$report$genes_file <- basename(genes_file)
  result$report$links_file <- basename(links_file)
  result$report <- .attach_snapshot_metadata(result$report, "genes_snapshot", genes_file, audit_path = audit_path)
  result$report <- .attach_snapshot_metadata(result$report, "links_snapshot", links_file, audit_path = audit_path)
  result$report$gene_records <- nrow(genes)
  result$report$gene_pathway_links <- nrow(links)
  result$report$raw_gene_pathway_links <- raw_link_count
  result$report$duplicate_gene_pathway_links_removed <- raw_link_count - nrow(links)
  result$report$network_supported_features <- sum(linked)
  result$report$network_support_coverage <- mean(linked)
  result$report$id_mapped <- sum(mapped)
  result$report$id_coverage <- mean(mapped)
  result$report$evidence_mapped <- sum(linked)
  result$report$evidence_coverage <- mean(linked)
  result$report$organism_prefix <- if (is.null(organism_prefix)) NA_character_ else organism_prefix
  result$report$pathways <- length(unique(links$pathway))
  result$report$padog_frequency_cap_99 <- padog$cap_99
  result$report$score_method <- "PADOG_gene_frequency_specificity"
  result$report$reference <- "Tarca_Xu_2012_PADOG"
  if (return_report) return(result)
  weights <- result$weights
  attr(weights, "prior_report") <- result$report
  weights
}

#' Build a bounded prior from a versioned Reactome UniProt snapshot
#'
#' Uses the outcome-independent gene-frequency weighting component of PADOG.
#' Proteins found in fewer Reactome pathways receive larger specificity scores;
#' proteins recurring across many pathways are down-weighted.
#'
#' @param feature_names Feature names required by the model.
#' @param snapshot_dir Directory containing the versioned Reactome mapping file.
#' @param feature_ids Optional UniProt identifiers aligned to feature_names.
#' @param feature_id_pattern Optional convenience prefix-removal regex used when feature_ids is NULL; explicit feature_ids is preferred for integrated multi-omics data.
#' @param file Optional explicit UniProt2Reactome file path/name.
#' @param organism Reactome organism label; default \code{"Homo sapiens"}.
#' @param strength,lower,upper Prior construction parameters; bounds must straddle one.
#' @param return_report Return diagnostics instead of only weights.
#' @param duplicate_canonical_action How to handle duplicate canonical IDs;
#'   the internal interaction scorer.
#' @param audit_path Whether diagnostics may include the absolute local snapshot path.
#' @references Tarca AL et al. Down-weighting overlapping genes improves gene
#'   set analysis. BMC Bioinformatics. 2012;13:136.
#' @noRd
get_reactome_snapshot_prior <- function(
    feature_names, snapshot_dir, feature_ids = NULL,
    feature_id_pattern = "^.*::", file = NULL,
    organism = "Homo sapiens",
    strength = 0.5, lower = 0.5, upper = 2, return_report = FALSE,
    duplicate_canonical_action = c("error", "allow"),
    audit_path = FALSE) {
  duplicate_canonical_action <- match.arg(duplicate_canonical_action)
  if (!dir.exists(snapshot_dir)) stop("snapshot_dir does not exist.")
  if (!is.character(organism) || length(organism) != 1L || is.na(organism) || !nzchar(organism)) {
    stop("organism must be one non-empty string.")
  }
  path <- .resolve_snapshot_file(
    snapshot_dir, file, "UniProt2Reactome_All_Levels\\.txt(\\.gz)?$",
    "Reactome UniProt2Reactome"
  )
  x <- utils::read.delim(
    path, header = FALSE, stringsAsFactors = FALSE, fill = TRUE,
    quote = "", comment.char = ""
  )
  if (ncol(x) < 6L || !nrow(x)) {
    stop("Unrecognized or empty Reactome UniProt2Reactome format.")
  }
  x <- x[x[[6]] == organism, , drop = FALSE]
  if (!nrow(x)) stop("Reactome snapshot contains no records for organism: ", organism)
  memberships <- unique(data.frame(
    gene = x[[1]], set = x[[2]], stringsAsFactors = FALSE
  ))
  padog <- .padog_gene_specificity_scores(memberships)
  scores <- padog$score
  ids <- .align_feature_ids(
    feature_names, feature_ids, feature_id_pattern,
    duplicate_canonical_action
  )
  feature_scores <- stats::setNames(as.numeric(scores[ids]), feature_names)
  result <- bounded_prior_weights(
    feature_scores, feature_names, strength, lower, upper, TRUE
  )
  result <- .attach_duplicate_mapping_report(result, ids, duplicate_canonical_action)
  mapped <- ids %in% memberships$gene
  .check_prior_coverage(mapped, "Reactome")
  membership_count <- table(memberships$gene)
  result$mapping <- data.frame(
    feature = feature_names,
    feature_id = unname(ids),
    reactome_uniprot = unname(ids),
    id_mapped = mapped,
    network_supported = mapped,
    pathway_memberships = ifelse(mapped, as.integer(membership_count[ids]), 0L),
    padog_frequency = ifelse(mapped, as.numeric(padog$adjusted_frequency[ids]), NA_real_),
    score = unname(result$scores),
    weight = unname(result$weights),
    stringsAsFactors = FALSE
  )
  result$report$source <- "Reactome"
  result$report$reactome_file <- basename(path)
  result$report <- .attach_snapshot_metadata(result$report, "snapshot", path, audit_path = audit_path)
  result$report$organism <- organism
  result$report$id_mapped <- sum(mapped)
  result$report$id_coverage <- mean(mapped)
  result$report$evidence_mapped <- sum(mapped)
  result$report$evidence_coverage <- mean(mapped)
  result$report$pathways <- length(unique(memberships$set))
  result$report$gene_pathway_links <- nrow(memberships)
  result$report$padog_frequency_cap_99 <- padog$cap_99
  result$report$score_method <- "PADOG_gene_frequency_specificity"
  result$report$reference <- "Tarca_Xu_2012_PADOG"
  if (return_report) return(result)
  weights <- result$weights
  attr(weights, "prior_report") <- result$report
  weights
}

#' Build a bounded prior from a versioned SIGNOR causal-signaling snapshot
#'
#' @param feature_names Feature names required by the model.
#' @param snapshot_dir Directory containing a versioned SIGNOR TSV snapshot.
#' @param feature_ids Optional SIGNOR-compatible IDs aligned to feature_names.
#' @param feature_id_pattern Optional convenience prefix-removal regex used when feature_ids is NULL; explicit feature_ids is preferred for integrated multi-omics data.
#' @param file Optional explicit SIGNOR file path/name.
#' @param protein_only Restrict edges to protein-protein interactions.
#' @param direction Network direction used for feature scoring.
#' @param duplicate_action How duplicated directed edges are aggregated.
#' @param strength,lower,upper Prior construction parameters.
#' @param return_report Return diagnostics instead of only weights.
#' @param duplicate_canonical_action How to handle duplicate canonical IDs;
#'   the internal interaction scorer.
#' @param audit_path Whether diagnostics may include the absolute local snapshot path.
#' @noRd
get_signor_snapshot_prior <- function(
    feature_names, snapshot_dir, feature_ids = NULL,
    feature_id_pattern = "^.*::", file = NULL, protein_only = TRUE,
    direction = c("both", "out", "in"), duplicate_action = c("max", "error", "mean", "sum"),
    strength = 0.5, lower = 0.5, upper = 2, return_report = FALSE,
    duplicate_canonical_action = c("error", "allow"),
    audit_path = FALSE) {
  if (!dir.exists(snapshot_dir)) stop("snapshot_dir does not exist.")
  if (!is.logical(protein_only) || length(protein_only) != 1L || is.na(protein_only)) stop("protein_only must be TRUE or FALSE.")
  direction <- match.arg(direction); duplicate_action <- match.arg(duplicate_action)
  duplicate_canonical_action <- match.arg(duplicate_canonical_action)
  path <- .resolve_snapshot_file(snapshot_dir, file, "signor.*\\.tsv(\\.gz)?$", "SIGNOR")
  x <- utils::read.delim(path, stringsAsFactors = FALSE, check.names = FALSE, fill = TRUE, quote = "")
  if (!all(c("IDA", "IDB", "SCORE") %in% names(x))) stop("Unrecognized SIGNOR format.")
  if (protein_only) {
    if (!all(c("TYPEA", "TYPEB") %in% names(x))) stop("SIGNOR protein_only=TRUE requires TYPEA and TYPEB columns.")
    x <- x[x$TYPEA == "protein" & x$TYPEB == "protein", , drop = FALSE]
  }
  if (!nrow(x)) stop("SIGNOR snapshot contains no eligible interactions.")
  # SIGNOR SCORE is signed (sign encodes activation/inhibition).  The prior
  # treats the magnitude as undirected interaction-evidence weight; using the
  # absolute value also avoids rejecting valid negative scores.
  raw_score <- as.character(x$SCORE)
  numeric_score <- suppressWarnings(as.numeric(raw_score))
  invalid_score <- is.na(numeric_score) | !is.finite(numeric_score)
  if (any(invalid_score)) {
    examples <- paste(
      utils::head(unique(raw_score[invalid_score]), 5L), collapse = ", "
    )
    stop(
      "SIGNOR SCORE must contain finite numeric values; invalid values include: ",
      examples, call. = FALSE
    )
  }
  weight <- abs(numeric_score)
  zero_score <- weight == 0
  zero_score_rows_dropped <- sum(zero_score)
  if (zero_score_rows_dropped) {
    warning(
      "Dropping ", zero_score_rows_dropped,
      " SIGNOR interaction row(s) with zero absolute SCORE.", call. = FALSE
    )
    x <- x[!zero_score, , drop = FALSE]
    weight <- weight[!zero_score]
  }
  if (!nrow(x)) {
    stop("SIGNOR snapshot has no positive-magnitude interaction scores.")
  }
  result <- get_network_prior(feature_names, data.frame(source = x$IDA, target = x$IDB, weight = weight),
    feature_ids = feature_ids, feature_id_pattern = feature_id_pattern,
    weight_col = "weight", direction = direction, edge_mode = "directed",
    duplicate_action = duplicate_action, strength = strength, lower = lower,
    upper = upper, return_report = TRUE,
    duplicate_canonical_action = duplicate_canonical_action)
  result$report$source <- "SIGNOR"; result$report$signor_file <- basename(path)
  result$report$score_sign_used <- "absolute_value"
  result$report$zero_score_rows_dropped <- zero_score_rows_dropped
  result$report <- .attach_snapshot_metadata(result$report, "snapshot", path, audit_path = audit_path)
  .check_prior_coverage(result$mapping$direction_eligible, "SIGNOR")
  result$report$protein_only <- protein_only
  if (return_report) return(result)
  weights <- result$weights; attr(weights, "prior_report") <- result$report; weights
}

#' Build a bounded miRNA prior from a supplied TargetScan context++ snapshot
#'
#' TargetScan context++ scores quantify predicted site efficacy; more negative
#' scores predict stronger repression.  OmicsBag requires a target-level
#' cumulative/total context++ column and converts it to predicted repression
#' using 1 - 2^score.  For each miRNA family, the mean predicted repression
#' across unique target genes is used as the feature score. Averaging rather
#' than summing avoids confounding regulatory efficacy with target-set size.
#'
#' @param feature_names Feature names required by the model.
#' @param snapshot_dir Directory containing a supplied TargetScan context++ file.
#' @param feature_ids Optional TargetScan miR Family IDs aligned to feature_names.
#' @param feature_id_pattern Optional prefix-removal regex used when feature_ids is NULL.
#' @param file Optional explicit TargetScan file path/name.
#' @param strength,lower,upper Prior construction parameters.
#' @param return_report Return diagnostics instead of only weights.
#' @param duplicate_canonical_action How duplicate canonical IDs are handled.
#' @param audit_path Whether diagnostics may include the absolute local snapshot path.
#' @references Agarwal V, Bell GW, Nam JW, Bartel DP. Predicting effective
#'   microRNA target sites in mammalian mRNAs. eLife. 2015;4:e05005.
#' @noRd
get_targetscan_snapshot_prior <- function(
    feature_names, snapshot_dir, feature_ids = NULL,
    feature_id_pattern = "^.*::", file = NULL,
    strength = 0.5, lower = 0.5, upper = 2, return_report = FALSE,
    duplicate_canonical_action = c("error", "allow"),
    audit_path = FALSE) {
  if (!dir.exists(snapshot_dir)) stop("snapshot_dir does not exist.")
  duplicate_canonical_action <- match.arg(duplicate_canonical_action)
  path <- .resolve_snapshot_file(
    snapshot_dir, file,
    "Predicted_Targets_Context_Scores.*\\.txt(\\.gz)?$",
    "TargetScan context++ targets"
  )
  x <- utils::read.delim(
    path, stringsAsFactors = FALSE, check.names = FALSE, fill = TRUE, quote = ""
  )
  if (!"Gene Symbol" %in% names(x)) {
    stop("Unrecognized TargetScan format: Gene Symbol is required.")
  }
  preferred_score_columns <- c(
    "Cumulative weighted context++ score",
    "Total context++ score",
    "Total weighted context++ score",
    "Cumulative context++ score"
  )
  lower_names <- tolower(names(x))
  score_index <- match(tolower(preferred_score_columns), lower_names)
  score_index <- score_index[!is.na(score_index)]
  v8_site <- all(c("miRNA", "weighted context++ score") %in% names(x))
  if (length(score_index)) {
    if (!all(c("miR Family", "Gene Symbol") %in% names(x))) {
      stop("TargetScan target-level format requires miR Family and Gene Symbol.")
    }
    score_col <- names(x)[score_index[1L]]
    raw_score <- suppressWarnings(as.numeric(as.character(x[[score_col]])))
    valid <- is.finite(raw_score) & !is.na(x[["miR Family"]]) &
      nzchar(as.character(x[["miR Family"]])) & !is.na(x[["Gene Symbol"]]) &
      nzchar(as.character(x[["Gene Symbol"]]))
    target_data <- data.frame(
      family = as.character(x[["miR Family"]][valid]),
      gene = as.character(x[["Gene Symbol"]][valid]),
      context_score = raw_score[valid], stringsAsFactors = FALSE
    )
    source_format <- "target_level_context++"
    aggregation <- "minimum_across_transcript_or_isoform_rows_then_mean_across_unique_target_genes"
  } else if (v8_site) {
    family_file <- .resolve_snapshot_file(
      snapshot_dir, NULL, "^miR_Family_Info\\.txt(\\.gz)?$", "TargetScan miRNA-family"
    )
    family_info <- utils::read.delim(
      family_file, stringsAsFactors = FALSE, check.names = FALSE, fill = TRUE, quote = ""
    )
    if (!all(c("miR family", "MiRBase ID", "Species ID") %in% names(family_info))) {
      stop("Unrecognized TargetScan miRNA-family format.", call. = FALSE)
    }
    family_info <- family_info[family_info[["Species ID"]] == 9606 &
      grepl("^hsa-", family_info[["MiRBase ID"]]), c("miR family", "MiRBase ID"), drop = FALSE]
    names(family_info) <- c("family", "mirna")
    family_info <- family_info[!duplicated(family_info$mirna), , drop = FALSE]
    raw_score <- suppressWarnings(as.numeric(as.character(x[["weighted context++ score"]])))
    tax_ok <- if ("Gene Tax ID" %in% names(x)) x[["Gene Tax ID"]] == 9606 else TRUE
    valid <- is.finite(raw_score) & tax_ok & grepl("^hsa-", x[["miRNA"]]) &
      !is.na(x[["Gene Symbol"]]) & nzchar(as.character(x[["Gene Symbol"]]))
    site_data <- data.frame(
      mirna = as.character(x[["miRNA"]][valid]), gene = as.character(x[["Gene Symbol"]][valid]),
      transcript = if ("Transcript ID" %in% names(x)) as.character(x[["Transcript ID"]][valid]) else "",
      context_score = raw_score[valid], stringsAsFactors = FALSE
    )
    site_data <- merge(site_data, family_info, by = "mirna", all = FALSE, sort = FALSE)
    if (!nrow(site_data)) stop("TargetScan v8 table contains no mapped human miRNA site scores.", call. = FALSE)
    # Sum sites within a transcript, retain the most favorable transcript for a
    # miRNA-target pair, then retain the most favorable same-family miRNA score.
    tx_key <- paste(site_data$family, site_data$mirna, site_data$gene, site_data$transcript, sep = "\\r")
    tx_score <- tapply(site_data$context_score, tx_key, sum)
    tx_parts <- strsplit(names(tx_score), "\\r", fixed = TRUE)
    tx_data <- data.frame(
      family = vapply(tx_parts, `[`, character(1), 1L),
      mirna = vapply(tx_parts, `[`, character(1), 2L),
      gene = vapply(tx_parts, `[`, character(1), 3L),
      context_score = as.numeric(tx_score), stringsAsFactors = FALSE
    )
    mirna_key <- paste(tx_data$family, tx_data$mirna, tx_data$gene, sep = "\\r")
    mirna_score <- tapply(tx_data$context_score, mirna_key, min)
    mirna_parts <- strsplit(names(mirna_score), "\\r", fixed = TRUE)
    target_data <- data.frame(
      family = vapply(mirna_parts, `[`, character(1), 1L),
      gene = vapply(mirna_parts, `[`, character(1), 3L),
      context_score = as.numeric(mirna_score), stringsAsFactors = FALSE
    )
    score_col <- "weighted context++ score"
    source_format <- "TargetScan_v8_site_level_context++"
    aggregation <- "sum_sites_within_transcript_minimum_across_transcripts_and_same_family_miRNAs_then_mean_across_unique_target_genes"
  } else {
    stop("TargetScan prior requires a target-level context++ score or the v8 site-level weighted context++ score format.", call. = FALSE)
  }
  if (!nrow(target_data)) stop("TargetScan context++ file contains no usable scores.", call. = FALSE)
  # Multiple target rows for a family-target pair are reduced to the most
  # favorable (lowest) context++ score.
  pair_key <- paste(target_data$family, target_data$gene, sep = "\r")
  pair_score <- tapply(target_data$context_score, pair_key, min)
  pair_parts <- strsplit(names(pair_score), "\r", fixed = TRUE)
  pair_family <- vapply(pair_parts, `[`, character(1), 1L)
  predicted_repression <- .targetscan_context_repression(as.numeric(pair_score))
  family_score <- tapply(predicted_repression, pair_family, mean)
  target_count <- table(pair_family)

  ids <- .align_feature_ids(
    feature_names, feature_ids, feature_id_pattern, duplicate_canonical_action
  )
  feature_scores <- stats::setNames(as.numeric(family_score[ids]), feature_names)
  feature_scores[!is.finite(feature_scores)] <- NA_real_
  result <- bounded_prior_weights(
    feature_scores, feature_names, strength, lower, upper, TRUE
  )
  result <- .attach_duplicate_mapping_report(result, ids, duplicate_canonical_action)
  mapped <- ids %in% names(family_score)
  .check_prior_coverage(mapped, "TargetScan")
  result$mapping <- data.frame(
    feature = feature_names,
    feature_id = unname(ids),
    targetscan_family = unname(ids),
    id_mapped = mapped,
    network_supported = mapped,
    target_count = ifelse(mapped, as.integer(target_count[ids]), 0L),
    mean_predicted_repression = ifelse(mapped, as.numeric(family_score[ids]), NA_real_),
    score = unname(result$scores),
    weight = unname(result$weights),
    stringsAsFactors = FALSE
  )
  result$report$source <- "TargetScan"
  result$report$targetscan_file <- basename(path)
  result$report$context_score_column <- score_col
  result$report$source_format <- source_format
  result$report$score_method <- "mean_predicted_repression_from_context++"
  result$report$aggregation <- aggregation
  result$report$reference <- "Agarwal_Bell_Nam_Bartel_2015_context++"
  result$report$target_pairs <- length(pair_score)
  result$report$miRNA_families <- length(family_score)
  result$report <- .attach_snapshot_metadata(
    result$report, "snapshot", path, audit_path = audit_path
  )
  result$report$id_mapped <- sum(mapped)
  result$report$id_coverage <- mean(mapped)
  result$report$evidence_mapped <- sum(mapped)
  result$report$evidence_coverage <- mean(mapped)
  result$report$omics_scope <- "miRNA"
  if (return_report) return(result)
  weights <- result$weights
  attr(weights, "prior_report") <- result$report
  weights
}
