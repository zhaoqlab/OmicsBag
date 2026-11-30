# Unified feature-annotation interface for OmicsBag.
#
# Built-in human annotation is distributed by OmicsBagNetworkData.
# User-supplied mappings use the same compact feature_mapping contract:
# feature_id, omics_type, target_id, target_id_type (optional; default "auto").
# Explicit target_id_type is recommended for user-supplied mappings.

.omicsbag_annotation_cache <- new.env(parent = emptyenv())

.omicsbag_builtin_annotation_dir <- function() {
  path <- system.file("extdata", "annotations", "human",
                     package = "OmicsBagNetworkData")
  if (!nzchar(path) || !dir.exists(path)) {
    stop("Automatic network annotation requires the optional package ",
         "'OmicsBagNetworkData'. Please install it from the project repository, ",
         "or provide network_snapshots/feature_mapping manually.", call. = FALSE)
  }
  normalizePath(path, winslash = "/", mustWork = TRUE)
}

.omicsbag_read_manifest <- function(path) {
  raw <- utils::read.delim(path, header = FALSE, stringsAsFactors = FALSE,
                           quote = "", comment.char = "", fill = TRUE,
                           check.names = FALSE)
  if (ncol(raw) < 2L || !nrow(raw)) {
    stop("manifest.tsv must contain two tab-separated columns.", call. = FALSE)
  }
  raw <- raw[, 1:2, drop = FALSE]
  names(raw) <- c("key", "value")
  # Accept both v1 key/value header and the earlier headerless key-value form.
  if (identical(tolower(raw$key[[1L]]), "key") &&
      identical(tolower(raw$value[[1L]]), "value")) {
    raw <- raw[-1L, , drop = FALSE]
  }
  if (anyNA(raw$key) || any(!nzchar(raw$key)) || anyDuplicated(raw$key)) {
    stop("manifest.tsv keys must be unique and non-empty.", call. = FALSE)
  }
  stats::setNames(as.character(raw$value), as.character(raw$key))
}

#' Validate an OmicsBag annotation bundle
#'
#' Checks the common OmicsBag annotation schema. The bundled human annotation
#' uses this same schema, and non-human users may provide a directory containing
#' the same files. The required files are manifest.tsv, genes.tsv.gz and gene_xref.tsv.gz;
#' feature_gene_map.tsv.gz, feature_gene_map_450k.tsv.gz,
#' feature_gene_map_rppa.tsv.gz and mirna_xref.tsv.gz are optional.
#'
#' @param path Annotation-bundle directory. NULL validates the bundled human
#'   annotation.
#' @return A diagnostic list, invisibly.
#' @export
validate_annotation_bundle <- function(path = NULL) {
  if (is.null(path)) path <- .omicsbag_builtin_annotation_dir()
  if (!is.character(path) || length(path) != 1L || is.na(path) || !dir.exists(path)) {
    stop("path must be one readable annotation-bundle directory.", call. = FALSE)
  }
  req <- c("manifest.tsv", "genes.tsv.gz", "gene_xref.tsv.gz")
  missing <- req[!file.exists(file.path(path, req))]
  if (length(missing)) {
    stop("Annotation bundle is missing required file(s): ",
         paste(missing, collapse = ", "), ".", call. = FALSE)
  }
  manifest <- .omicsbag_read_manifest(file.path(path, "manifest.tsv"))
  required_manifest <- c("bundle_schema_version", "tax_id")
  absent_manifest <- setdiff(required_manifest, names(manifest))
  if (length(absent_manifest)) {
    stop("manifest.tsv is missing required key(s): ",
         paste(absent_manifest, collapse = ", "), ".", call. = FALSE)
  }

  genes <- utils::read.delim(file.path(path, "genes.tsv.gz"),
                             stringsAsFactors = FALSE, check.names = FALSE)
  gene_req <- c("canonical_gene_id", "gene_symbol", "tax_id")
  if (!all(gene_req %in% names(genes))) {
    stop("genes.tsv.gz must contain: ", paste(gene_req, collapse = ", "), ".",
         call. = FALSE)
  }
  if (!nrow(genes) || anyNA(genes$canonical_gene_id) ||
      any(!nzchar(genes$canonical_gene_id)) || anyDuplicated(genes$canonical_gene_id)) {
    stop("genes.tsv.gz canonical_gene_id must be unique and non-empty.", call. = FALSE)
  }

  xref <- utils::read.delim(file.path(path, "gene_xref.tsv.gz"),
                            stringsAsFactors = FALSE, check.names = FALSE)
  xref_req <- c("canonical_gene_id", "xref_type", "xref_id", "ambiguous")
  if (!all(xref_req %in% names(xref))) {
    stop("gene_xref.tsv.gz must contain: ", paste(xref_req, collapse = ", "), ".",
         call. = FALSE)
  }
  if (!nrow(xref) || anyNA(xref$xref_type) || anyNA(xref$xref_id) ||
      any(!nzchar(xref$xref_type)) || any(!nzchar(xref$xref_id))) {
    stop("gene_xref.tsv.gz identifiers must be non-empty.", call. = FALSE)
  }
  amb <- toupper(as.character(xref$ambiguous)) %in% c("TRUE", "T", "1")
  key <- paste(xref$xref_type, xref$xref_id, sep = "\r")
  key_index <- match(key, unique(key))
  distinct_pair <- !duplicated(paste(key, xref$canonical_gene_id, sep = "\r"))
  per_key_gene_n <- tabulate(key_index[distinct_pair], nbins = max(key_index))
  expected <- per_key_gene_n[key_index] > 1L
  if (any(amb != expected)) {
    stop("gene_xref.tsv.gz ambiguous flags are inconsistent with multi-gene mappings.",
         call. = FALSE)
  }
  missing_gene <- setdiff(unique(xref$canonical_gene_id), genes$canonical_gene_id)
  if (length(missing_gene)) {
    stop("gene_xref.tsv.gz references canonical_gene_id values absent from genes.tsv.gz.",
         call. = FALSE)
  }

  feature_files <- c("feature_gene_map.tsv.gz", "feature_gene_map_450k.tsv.gz",
                     "feature_gene_map_rppa.tsv.gz")
  feature_files <- feature_files[file.exists(file.path(path, feature_files))]
  if (length(feature_files)) {
    for (feature_file in feature_files) {
      fm <- utils::read.delim(file.path(path, feature_file),
                              stringsAsFactors = FALSE, check.names = FALSE)
      fm_req <- c("feature_id", "canonical_gene_id", "feature_type")
      if (!all(fm_req %in% names(fm))) {
        stop(feature_file, " must contain: ", paste(fm_req, collapse = ", "), ".",
             call. = FALSE)
      }
      mapped <- !is.na(fm$canonical_gene_id) & nzchar(fm$canonical_gene_id)
      if (any(mapped & !fm$canonical_gene_id %in% genes$canonical_gene_id)) {
        stop(feature_file, " references canonical_gene_id values absent from genes.tsv.gz.",
             call. = FALSE)
      }
    }
  }
  mirna_file <- file.path(path, "mirna_xref.tsv.gz")
  if (file.exists(mirna_file)) {
    mx <- utils::read.delim(mirna_file, stringsAsFactors = FALSE, check.names = FALSE)
    mx_req <- c("canonical_mirna_id", "xref_type", "xref_id", "tax_id", "ambiguous")
    if (!all(mx_req %in% names(mx))) {
      stop("mirna_xref.tsv.gz must contain: ", paste(mx_req, collapse = ", "), ".",
           call. = FALSE)
    }
    # TargetScan family is a many-miRNA-to-one-family source relation, not an
    # input identifier resolver. Its shared family IDs are therefore valid and
    # must not be classified as ambiguous identities.
    mx_identity <- mx$xref_type != "targetscan_family"
    mx_amb <- toupper(as.character(mx$ambiguous[mx_identity])) %in% c("TRUE", "T", "1")
    mx_key <- paste(mx$xref_type[mx_identity], mx$xref_id[mx_identity], sep = "\r")
    mx_index <- match(mx_key, unique(mx_key))
    mx_pair <- !duplicated(paste(mx_key, mx$canonical_mirna_id[mx_identity], sep = "\r"))
    mx_per_key_n <- tabulate(mx_index[mx_pair], nbins = max(mx_index))
    mx_expected <- mx_per_key_n[mx_index] > 1L
    if (length(mx_amb) && any(mx_amb != mx_expected)) {
      stop("mirna_xref.tsv.gz ambiguous flags are inconsistent with multi-miRNA mappings.",
           call. = FALSE)
    }
  }
  out <- list(
    path = normalizePath(path, winslash = "/", mustWork = TRUE),
    manifest = manifest,
    genes = nrow(genes),
    gene_xref = nrow(xref),
    ambiguous_xref_keys = sum(per_key_gene_n > 1L),
    feature_map = if (length(feature_files)) paste(basename(feature_files), collapse = ";") else NA_character_,
    mirna_xref = if (file.exists(mirna_file)) basename(mirna_file) else NA_character_
  )
  invisible(out)
}

#' Load an OmicsBag annotation bundle
#'
#' @param path Annotation-bundle directory. NULL loads the bundled human v1
#'   annotation.
#' @param validate Validate the bundle before loading.
#' @return A list containing manifest, genes, gene_xref, optional feature_gene_map,
#'   and optional mirna_xref tables.
#' @export
load_annotation_bundle <- function(path = NULL, validate = TRUE) {
  if (is.null(path)) path <- .omicsbag_builtin_annotation_dir()
  path <- normalizePath(path, winslash = "/", mustWork = TRUE)
  cache_key <- path
  if (exists(cache_key, envir = .omicsbag_annotation_cache, inherits = FALSE)) {
    return(get(cache_key, envir = .omicsbag_annotation_cache, inherits = FALSE))
  }
  if (isTRUE(validate)) validate_annotation_bundle(path)
  manifest <- .omicsbag_read_manifest(file.path(path, "manifest.tsv"))
  genes <- utils::read.delim(file.path(path, "genes.tsv.gz"),
                             stringsAsFactors = FALSE, check.names = FALSE)
  xref <- utils::read.delim(file.path(path, "gene_xref.tsv.gz"),
                            stringsAsFactors = FALSE, check.names = FALSE)
  xref$ambiguous <- toupper(as.character(xref$ambiguous)) %in% c("TRUE", "T", "1")
  if ("is_primary" %in% names(xref)) {
    xref$is_primary <- toupper(as.character(xref$is_primary)) %in% c("TRUE", "T", "1")
  }
  feature_candidates <- file.path(path, c("feature_gene_map.tsv.gz",
                                          "feature_gene_map_450k.tsv.gz",
                                          "feature_gene_map_rppa.tsv.gz"))
  feature_candidates <- feature_candidates[file.exists(feature_candidates)]
  feature_map <- if (length(feature_candidates)) {
    tables <- lapply(feature_candidates, function(f) {
      utils::read.delim(f, stringsAsFactors = FALSE, check.names = FALSE)
    })
    all_names <- unique(unlist(lapply(tables, names), use.names = FALSE))
    tables <- lapply(tables, function(z) {
      missing <- setdiff(all_names, names(z))
      for (nm in missing) z[[nm]] <- NA_character_
      z[, all_names, drop = FALSE]
    })
    do.call(rbind, tables)
  } else NULL
  mirna_path <- file.path(path, "mirna_xref.tsv.gz")
  mirna <- if (file.exists(mirna_path)) {
    z <- utils::read.delim(mirna_path, stringsAsFactors = FALSE, check.names = FALSE)
    if ("ambiguous" %in% names(z)) {
      z$ambiguous <- toupper(as.character(z$ambiguous)) %in% c("TRUE", "T", "1")
    }
    z
  } else NULL
  precursor_path <- file.path(path, "mirna_precursor_to_mature_v22.tsv.gz")
  precursor_map <- if (file.exists(precursor_path)) {
    utils::read.delim(precursor_path, stringsAsFactors = FALSE, check.names = FALSE)
  } else NULL
  out <- list(path = path, manifest = manifest, genes = genes,
              gene_xref = xref, feature_gene_map = feature_map,
              mirna_xref = mirna, mirna_precursor_map = precursor_map)
  class(out) <- c("omicsbag_annotation_bundle", "list")
  if (isTRUE(validate)) assign(cache_key, out, envir = .omicsbag_annotation_cache)
  out
}

.omicsbag_read_feature_mapping <- function(feature_mapping) {
  if (is.null(feature_mapping)) return(NULL)
  if (is.character(feature_mapping) && length(feature_mapping) == 1L &&
      !is.na(feature_mapping) && file.exists(feature_mapping)) {
    feature_mapping <- .omicsbag_read_tabular_data(
      feature_mapping, format = "auto", label = "feature_mapping"
    )
  }
  if (!is.data.frame(feature_mapping)) {
    stop("feature_mapping must be a data.frame or a TSV/TXT/CSV/JSON/JSONL file path.",
         call. = FALSE)
  }
  required <- c("feature_id", "omics_type", "target_id")
  missing <- setdiff(required, names(feature_mapping))
  if (length(missing)) {
    stop("feature_mapping is missing required column(s): ",
         paste(missing, collapse = ", "), ".", call. = FALSE)
  }
  if (!"target_id_type" %in% names(feature_mapping)) {
    warning(
      "feature_mapping has no target_id_type column; using target_id_type='auto'. ",
      "For reproducible user-supplied mappings, explicitly declare the identifier type ",
      "(for example symbol, ensembl_gene, entrez, uniprot, mature_name, or raw).",
      call. = FALSE
    )
    feature_mapping$target_id_type <- "auto"
  }
  keep <- c("feature_id", "omics_type", "target_id", "target_id_type",
            intersect(c("relation", "source", "platform", "genome_build"),
                      names(feature_mapping)))
  keep <- c(keep, intersect(c("candidate_uniprot", "candidate_symbol",
                              "selected_id", "selection_reason",
                              "normalization_status", "mapping_status"),
                            names(feature_mapping)))
  feature_mapping <- feature_mapping[, keep, drop = FALSE]
  for (nm in c("feature_id", "omics_type", "target_id", "target_id_type")) {
    feature_mapping[[nm]] <- as.character(feature_mapping[[nm]])
    if (anyNA(feature_mapping[[nm]]) || any(!nzchar(feature_mapping[[nm]]))) {
      stop("feature_mapping column '", nm, "' may not contain missing/empty values.",
           call. = FALSE)
    }
  }
  feature_mapping$omics_type <- .omicsbag_normalize_omics_type(feature_mapping$omics_type)
  feature_mapping$target_id_type <- tolower(gsub("[^A-Za-z0-9]+", "_",
                                                 feature_mapping$target_id_type))
  feature_mapping
}

#' Normalize common raw feature identifiers into the feature_mapping contract
#'
#' This is an interface helper only. It does not alter network scoring or
#' identifier databases. Protein identifiers such as code{SYMBOL|P12345},
#' code{P12345|SYMBOL}, and code{sp|P12345|NAME} are reduced to the stable
#' UniProt accession; other identifiers are retained and labelled for the
#' normal annotation resolver.
#'
#' @param feature_names Character vector of model feature names.
#' @param omics_type Optional single omics type or named block-to-type vector.
#' @param omics_groups Optional named feature-to-block assignment.
#' @param target_id Optional replacement target IDs, one per feature.
#' @param target_id_type Optional replacement target ID type, one per feature.
#' @param protein_id_preference Candidate resolution order for protein blocks;
#'   defaults to code{c("uniprot", "symbol")}.
#' @param annotation_bundle Optional annotation bundle used to validate protein
#'   candidates. The bundled human annotation is used when available.
#' @return A data.frame suitable for the code{feature_mapping} argument.
#' @export
normalize_feature_mapping <- function(feature_names, omics_type = NULL,
                                      omics_groups = NULL, target_id = NULL,
                                      target_id_type = NULL,
                                      protein_id_preference = c("uniprot", "symbol"),
                                      annotation_bundle = NULL) {
  if (!is.character(feature_names) || !length(feature_names) ||
      anyNA(feature_names) || any(!nzchar(feature_names)) ||
      anyDuplicated(feature_names)) {
    stop("feature_names must contain unique, non-empty character IDs.", call. = FALSE)
  }
  aligned <- .omicsbag_align_network_groups(
    feature_names = feature_names,
    omics_groups = omics_groups,
    omics_type = omics_type
  )
  types <- unname(aligned$groups[feature_names])
  if (!is.null(target_id)) {
    if (!is.character(target_id) || length(target_id) != length(feature_names) ||
        anyNA(target_id) || any(!nzchar(target_id))) {
      stop("target_id must be NULL or one non-empty ID per feature.", call. = FALSE)
    }
  }
  if (!is.null(target_id_type)) {
    if (!is.character(target_id_type) || length(target_id_type) != length(feature_names) ||
        anyNA(target_id_type) || any(!nzchar(target_id_type))) {
      stop("target_id_type must be NULL or one non-empty type per feature.", call. = FALSE)
    }
  }
  protein_id_preference <- match.arg(protein_id_preference,
                                     c("uniprot", "symbol"), several.ok = TRUE)
  is_uniprot <- function(x) {
    x <- toupper(sub("^UNIPROT:", "", x, ignore.case = TRUE))
    x <- sub("-[0-9]+$", "", x)
    grepl("^(?:[A-Z][0-9][A-Z0-9]{3}[0-9]|[A-Z][0-9][A-Z0-9]{3}[0-9][A-Z0-9]{4})$",
          x, perl = TRUE)
  }
  normalize_uniprot <- function(x) {
    x <- toupper(sub("^UNIPROT:", "", x, ignore.case = TRUE))
    sub("-[0-9]+$", "", x)
  }
  bundle <- if (inherits(annotation_bundle, "omicsbag_annotation_bundle")) {
    annotation_bundle
  } else if (!is.null(annotation_bundle)) {
    load_annotation_bundle(annotation_bundle)
  } else if (requireNamespace("OmicsBagNetworkData", quietly = TRUE)) {
    tryCatch(load_annotation_bundle(), error = function(e) NULL)
  } else NULL
  gene_lookup <- if (!is.null(bundle)) {
    .omicsbag_xref_lookup(bundle$gene_xref, "canonical_gene_id")
  } else NULL
  clean <- feature_names
  for (i in seq_along(clean)) {
    clean[[i]] <- sub("^[^:]+::", "", clean[[i]])
  }
  ids <- if (is.null(target_id)) clean else target_id
  types_out <- if (is.null(target_id_type)) rep(NA_character_, length(ids)) else target_id_type
  candidate_uniprot <- rep(NA_character_, length(ids))
  candidate_symbol <- rep(NA_character_, length(ids))
  selection_reason <- rep("non_protein_default", length(ids))
  mapping_status <- rep("unvalidated", length(ids))
  for (i in seq_along(ids)) {
    if (!is.na(types_out[[i]]) && nzchar(types_out[[i]])) next
    tokens <- unlist(strsplit(ids[[i]], "\\|", fixed = FALSE), use.names = FALSE)
    if (types[[i]] %in% c("PROTEIN", "PHOSPHOPROTEIN")) {
      up <- tokens[is_uniprot(tokens)]
      if (length(up)) candidate_uniprot[[i]] <- normalize_uniprot(up[[1L]])
      non_id <- tokens[!is_uniprot(tokens) &
                        !tolower(tokens) %in% c("sp", "tr", "uniprot") &
                        !grepl("_", tokens, fixed = TRUE) &
                        nzchar(tokens)]
      if (length(non_id)) {
        candidate_symbol[[i]] <- non_id[[1L]]
      } else if (!is_uniprot(ids[[i]]) && !grepl("\\|", ids[[i]], fixed = FALSE)) {
        candidate_symbol[[i]] <- ids[[i]]
      }
      values <- list(uniprot = candidate_uniprot[[i]],
                     symbol = candidate_symbol[[i]])
      values <- values[protein_id_preference]
      values <- values[!is.na(unlist(values)) & nzchar(unlist(values))]
      if (!length(values)) {
        types_out[[i]] <- "auto"
        mapping_status[[i]] <- "unresolved"
        selection_reason[[i]] <- "no_candidate_id"
        next
      }
      selected_type <- names(values)[[1L]]
      selected_id <- unname(values[[1L]])
      if (!is.null(bundle)) {
        canonical <- lapply(names(values), function(candidate_type) {
          .omicsbag_match_gene_target(values[[candidate_type]], candidate_type,
                                      bundle, gene_lookup)
        })
        names(canonical) <- names(values)
        canonical <- unlist(canonical)
        valid <- !is.na(canonical)
        if (sum(valid) > 1L && length(unique(canonical[valid])) > 1L) {
          mapping_status[[i]] <- "mapping_conflict"
          selection_reason[[i]] <- "candidate_ids_map_to_different_genes"
        } else {
          selected_canonical <- canonical[[selected_type]]
          if (is.na(selected_canonical)) {
            fallback <- names(canonical)[valid]
            if (length(fallback)) {
              selected_type <- fallback[[1L]]
              selected_id <- unname(values[[selected_type]])
              selection_reason[[i]] <- paste0("fallback_", selected_type, "_annotation_resolved")
              mapping_status[[i]] <- "mapped"
            } else {
              selection_reason[[i]] <- "candidates_unresolved_by_annotation"
              mapping_status[[i]] <- "unresolved"
            }
          } else {
            selection_reason[[i]] <- paste0("preferred_", selected_type, "_annotation_resolved")
            mapping_status[[i]] <- "mapped"
          }
        }
      } else {
        selection_reason[[i]] <- paste0("preferred_", selected_type, "_unvalidated")
      }
      ids[[i]] <- selected_id
      types_out[[i]] <- selected_type
    } else {
      types_out[[i]] <- "auto"
    }
  }
  data.frame(
    feature_id = feature_names,
    omics_type = types,
    target_id = as.character(ids),
    target_id_type = tolower(gsub("[^A-Za-z0-9]+", "_", types_out)),
    candidate_uniprot = candidate_uniprot,
    candidate_symbol = candidate_symbol,
    selected_id = as.character(ids),
    selection_reason = selection_reason,
    normalization_status = selection_reason,
    mapping_status = mapping_status,
    stringsAsFactors = FALSE
  )
}

.omicsbag_guess_id_types <- function(id) {
  if (grepl("^ENSG[0-9]+(\\.[0-9]+)?$", id, ignore.case = TRUE)) return("ensembl_gene")
  if (grepl("^ENST[0-9]+(\\.[0-9]+)?$", id, ignore.case = TRUE)) return("ensembl_transcript")
  if (grepl("^HGNC:[0-9]+$", id, ignore.case = TRUE)) return("hgnc")
  if (grepl("^MIMAT[0-9]+$", id, ignore.case = TRUE)) return("mirbase_accession")
  if (grepl("^[a-z]{3}-", id)) return("mature_name")
  if (grepl("^cg[0-9]+$", id, ignore.case = TRUE)) return("methylation_probe")
  if (grepl("^[0-9]+$", id)) return("entrez")
  # UniProt accessions overlap ordinary symbols; try only after primary symbols.
  c("symbol", "uniprot", "alias_symbol", "previous_symbol")
}

.omicsbag_xref_lookup <- function(xref, canonical_column, type_column = "xref_type",
                                  id_column = "xref_id") {
  xref <- xref[!xref$ambiguous, c(canonical_column, type_column, id_column), drop = FALSE]
  names(xref) <- c("canonical", "type", "id")
  xref <- unique(xref)
  key <- paste(xref$type, xref$id, sep = "\r")
  n <- tabulate(match(key, unique(key)), nbins = length(unique(key)))
  keep <- n[match(key, unique(key))] == 1L
  stats::setNames(xref$canonical[keep], key[keep])
}

.omicsbag_match_gene_target <- function(target_id, target_type, bundle, lookup = NULL) {
  xref <- bundle$gene_xref
  genes <- bundle$genes
  original <- target_id
  normalized <- sub("\\.[0-9]+$", "", target_id)
  if (target_type == "canonical_gene") {
    hit <- genes$canonical_gene_id == normalized
    if (sum(hit) == 1L) return(normalized)
    return(NA_character_)
  }
  candidates <- if (target_type == "auto") .omicsbag_guess_id_types(target_id) else target_type
  for (tp in candidates) {
    query <- if (tp %in% c("ensembl_gene", "ensembl_transcript")) normalized else original
    if (!is.null(lookup)) {
      hit <- unname(lookup[paste(tp, query, sep = "\r")])
      if (length(hit) && !is.na(hit)) return(hit)
    } else {
      idx <- xref$xref_type == tp & xref$xref_id == query & !xref$ambiguous
      ids <- unique(xref$canonical_gene_id[idx])
      if (length(ids) == 1L) return(ids)
    }
  }
  NA_character_
}

.omicsbag_match_mirna_target <- function(target_id, target_type, bundle, lookup = NULL) {
  x <- bundle$mirna_xref
  if (is.null(x) || !nrow(x)) return(NA_character_)
  if (target_type == "canonical_mirna") {
    if (target_id %in% x$canonical_mirna_id) return(target_id)
    return(NA_character_)
  }
  candidates <- if (target_type == "auto") .omicsbag_guess_id_types(target_id) else target_type
  for (tp in candidates) {
    if (!is.null(lookup)) {
      hit <- unname(lookup[paste(tp, target_id, sep = "\r")])
      if (length(hit) && !is.na(hit)) return(hit)
    } else {
      idx <- x$xref_type == tp & x$xref_id == target_id & !x$ambiguous
      ids <- unique(x$canonical_mirna_id[idx])
      if (length(ids) == 1L) return(ids)
    }
  }
  NA_character_
}

.omicsbag_auto_feature_mapping <- function(feature_names, groups, bundle) {
  feature_map <- bundle$feature_gene_map
  precursor_map <- bundle$mirna_precursor_map
  # A 450K bundle has hundreds of thousands of probe-to-gene rows. Index once
  # before iterating model features; repeatedly comparing every probe to the
  # full table would make real methylation input effectively quadratic.
  feature_map_index <- NULL
  if (!is.null(feature_map) && nrow(feature_map)) {
    mapped <- !is.na(feature_map$canonical_gene_id) &
      nzchar(feature_map$canonical_gene_id)
    if ("mapping_status" %in% names(feature_map)) {
      mapped <- mapped & feature_map$mapping_status == "mapped"
    }
    feature_map <- feature_map[mapped, , drop = FALSE]
    if (nrow(feature_map)) {
      feature_map_index <- split(seq_len(nrow(feature_map)),
                                 feature_map$feature_id)
    }
  }
  group_values <- unname(groups[feature_names])
  block_types <- .omicsbag_normalize_omics_type(group_values)
  raw_ids <- feature_names
  prefixes <- paste0(group_values, "::")
  prefixed <- startsWith(raw_ids, prefixes)
  raw_ids[prefixed] <- substring(raw_ids[prefixed], nchar(prefixes[prefixed]) + 1L)

  mirna_map_index <- NULL
  if (!is.null(precursor_map) && nrow(precursor_map) &&
      all(c("feature_id", "target_id", "target_id_type") %in% names(precursor_map))) {
    mirna_map_index <- split(seq_len(nrow(precursor_map)), precursor_map$feature_id)
  }

  # The bundled feature map now covers both Illumina 450K probes and TCGA
  # RPPA peptide targets. Protein/RPPA rows remain distinct features while
  # resolving to one or more canonical genes.
  meth <- block_types %in% c("METHYLATION", "PROTEIN", "PHOSPHOPROTEIN") &
    !is.null(feature_map_index)
  meth_indices <- which(meth)
  meth_hits <- if (length(meth_indices)) feature_map_index[raw_ids[meth_indices]] else list()
  meth_counts <- lengths(meth_hits)
  has_meth_map <- logical(length(feature_names))
  if (length(meth_indices)) has_meth_map[meth_indices] <- meth_counts > 0L

  mapped_rows <- NULL
  if (any(has_meth_map)) {
    hit_indices <- meth_indices[meth_counts > 0L]
    feature_map_rows <- unlist(meth_hits[meth_counts > 0L], use.names = FALSE)
    repeats <- meth_counts[meth_counts > 0L]
    mapped_rows <- data.frame(
      feature_id = rep(feature_names[hit_indices], repeats),
      omics_type = rep(block_types[hit_indices], repeats),
      target_id = feature_map$canonical_gene_id[feature_map_rows],
      target_id_type = "canonical_gene",
      relation = if ("relation" %in% names(feature_map)) feature_map$relation[feature_map_rows] else NA_character_,
      source = if ("source" %in% names(feature_map)) feature_map$source[feature_map_rows] else "bundled_annotation",
      stringsAsFactors = FALSE
    )
  }

  mirna_indices <- which(block_types == "MIRNA" & !is.null(mirna_map_index))
  mirna_hits <- if (length(mirna_indices)) mirna_map_index[raw_ids[mirna_indices]] else list()
  mirna_counts <- lengths(mirna_hits)
  has_mirna_map <- logical(length(feature_names))
  if (length(mirna_indices)) has_mirna_map[mirna_indices] <- mirna_counts > 0L
  if (any(has_mirna_map)) {
    hit_indices <- mirna_indices[mirna_counts > 0L]
    map_rows <- unlist(mirna_hits[mirna_counts > 0L], use.names = FALSE)
    repeats <- mirna_counts[mirna_counts > 0L]
    mirna_rows <- data.frame(
      feature_id = rep(feature_names[hit_indices], repeats),
      omics_type = rep(block_types[hit_indices], repeats),
      target_id = precursor_map$target_id[map_rows],
      target_id_type = precursor_map$target_id_type[map_rows],
      relation = if ("relation" %in% names(precursor_map)) precursor_map$relation[map_rows] else NA_character_,
      source = if ("source" %in% names(precursor_map)) precursor_map$source[map_rows] else "bundled_annotation",
      stringsAsFactors = FALSE
    )
    mapped_rows <- if (is.null(mapped_rows)) mirna_rows else rbind(mapped_rows, mirna_rows)
  }

  generic_indices <- which(!has_meth_map & !has_mirna_map)
  generic_rows <- data.frame(
    feature_id = feature_names[generic_indices],
    omics_type = block_types[generic_indices],
    target_id = raw_ids[generic_indices],
    target_id_type = rep("auto", length(generic_indices)),
    relation = rep(NA_character_, length(generic_indices)),
    source = rep("auto_input_id", length(generic_indices)),
    stringsAsFactors = FALSE
  )
  if (is.null(mapped_rows)) generic_rows else rbind(generic_rows, mapped_rows)
}

#' Resolve model features to a common OmicsBag feature mapping
#'
#' Built-in human annotations and user mappings converge on the same four-column
#' contract: feature_id, omics_type, target_id, target_id_type. Optional
#' relation/source columns are retained. A feature may occur on multiple rows to
#' represent one-to-many biological mappings (for example a methylation probe
#' linked to multiple genes).
#'
#' @param feature_names Unique model feature names.
#' @param omics_groups Named feature-to-block assignment, or NULL for one block.
#' @param omics_type Omics type for a single block, or block-to-type mapping.
#' @param feature_mapping Optional data.frame or TSV/TXT/CSV/JSON/JSONL table with required columns
#'   feature_id, omics_type, target_id and optional target_id_type. Explicit target_id_type is recommended for user-supplied mappings.
#' @param annotation_bundle NULL for bundled human annotation, a bundle path, or
#'   a loaded object from load_annotation_bundle().
#' @param warn_unmapped Emit a summary warning for targets that cannot be
#'   resolved by the selected annotation bundle.
#' @return A standardized mapping data.frame with canonical_entity_id and
#'   mapping_status added.
#' @export
resolve_feature_mapping <- function(feature_names, omics_groups = NULL,
                                    omics_type = NULL, feature_mapping = NULL,
                                    annotation_bundle = NULL,
                                    warn_unmapped = TRUE) {
  aligned <- .omicsbag_align_network_groups(feature_names, omics_groups, omics_type)
  groups <- aligned$groups
  supplied <- .omicsbag_read_feature_mapping(feature_mapping)
  if (!requireNamespace("OmicsBagNetworkData", quietly = TRUE) &&
      !is.null(supplied) && is.null(annotation_bundle)) {
    unknown <- setdiff(unique(supplied$feature_id), feature_names)
    if (length(unknown)) {
      stop("feature_mapping contains feature_id values absent from the model: ",
           paste(utils::head(unknown, 10L), collapse = ", "),
           if (length(unknown) > 10L) " ..." else "", ".", call. = FALSE)
    }
    expected_type <- .omicsbag_normalize_omics_type(groups[supplied$feature_id])
    if (any(supplied$omics_type != expected_type)) {
      stop("feature_mapping omics_type disagrees with model omics_groups.", call. = FALSE)
    }
    supplied$canonical_entity_id <- as.character(supplied$target_id)
    supplied$mapping_status <- "raw_custom_id"
    supplied <- supplied[order(match(supplied$feature_id, feature_names)), , drop = FALSE]
    rownames(supplied) <- NULL
    return(supplied)
  }
  bundle <- if (inherits(annotation_bundle, "omicsbag_annotation_bundle")) {
    annotation_bundle
  } else {
    load_annotation_bundle(annotation_bundle)
  }
  auto <- .omicsbag_auto_feature_mapping(feature_names, groups, bundle)
  if (!is.null(supplied)) {
    unknown <- setdiff(unique(supplied$feature_id), feature_names)
    if (length(unknown)) {
      stop("feature_mapping contains feature_id values absent from the model: ",
           paste(utils::head(unknown, 10L), collapse = ", "),
           if (length(unknown) > 10L) " ..." else "", ".", call. = FALSE)
    }
    expected_type <- .omicsbag_normalize_omics_type(groups[supplied$feature_id])
    if (any(supplied$omics_type != expected_type)) {
      bad <- which(supplied$omics_type != expected_type)
      stop("feature_mapping omics_type disagrees with model omics_groups for: ",
           paste(utils::head(unique(supplied$feature_id[bad]), 10L), collapse = ", "),
           ".", call. = FALSE)
    }
    auto <- auto[!auto$feature_id %in% unique(supplied$feature_id), , drop = FALSE]
    for (nm in setdiff(names(auto), names(supplied))) {
      supplied[[nm]] <- rep(NA_character_, nrow(supplied))
    }
    for (nm in setdiff(names(supplied), names(auto))) {
      auto[[nm]] <- rep(NA_character_, nrow(auto))
    }
    mapping <- rbind(auto[, names(supplied), drop = FALSE], supplied)
  } else mapping <- auto

  mapping$canonical_entity_id <- NA_character_
  mapping$mapping_status <- "unresolved"
  gene_lookup <- NULL
  mirna_lookup <- NULL
  types <- .omicsbag_normalize_omics_type(mapping$omics_type)
  gene_canonical <- types != "MIRNA" & mapping$target_id_type == "canonical_gene"
  if (any(gene_canonical)) {
    ids <- sub("\\.[0-9]+$", "", mapping$target_id[gene_canonical])
    matched <- ids %in% bundle$genes$canonical_gene_id
    rows <- which(gene_canonical)
    mapping$canonical_entity_id[rows[matched]] <- ids[matched]
    mapping$mapping_status[rows[matched]] <- "mapped"
  }
  # TCGA RNA and ASCAT CNV matrices use versioned Ensembl gene IDs. Resolve
  # these directly against the canonical gene master in one vectorized pass.
  auto_ensembl <- types != "MIRNA" & mapping$target_id_type == "auto" &
    grepl("^ENSG[0-9]+(\\.[0-9]+)?(_PAR_Y)?$", mapping$target_id, ignore.case = TRUE)
  if (any(auto_ensembl)) {
    ids <- sub("\\.[0-9]+(_PAR_Y)?$", "", mapping$target_id[auto_ensembl])
    matched <- ids %in% bundle$genes$canonical_gene_id
    rows <- which(auto_ensembl)
    mapping$canonical_entity_id[rows[matched]] <- ids[matched]
    mapping$mapping_status[rows[matched]] <- "mapped"
  }
  # Ensembl-shaped identifiers have already been resolved (or conclusively
  # found absent) against the canonical master; do not build a million-row xref
  # index merely to re-check the few unmatched PAR/Y IDs.
  for (i in which(mapping$mapping_status == "unresolved" & !auto_ensembl)) {
    type <- types[[i]]
    target_type <- mapping$target_id_type[[i]]
    if (type == "MIRNA") {
      if (is.null(mirna_lookup) && !is.null(bundle$mirna_xref)) {
        mirna_lookup <- .omicsbag_xref_lookup(bundle$mirna_xref, "canonical_mirna_id")
      }
      cid <- .omicsbag_match_mirna_target(mapping$target_id[[i]], target_type, bundle, mirna_lookup)
      if (!is.na(cid)) {
        mapping$canonical_entity_id[[i]] <- cid
        mapping$mapping_status[[i]] <- "mapped"
      }
    } else {
      if (is.null(gene_lookup)) {
        gene_lookup <- .omicsbag_xref_lookup(bundle$gene_xref, "canonical_gene_id")
      }
      cid <- .omicsbag_match_gene_target(mapping$target_id[[i]], target_type, bundle, gene_lookup)
      if (!is.na(cid)) {
        mapping$canonical_entity_id[[i]] <- cid
        mapping$mapping_status[[i]] <- "mapped"
      }
    }
  }
  # Keep raw user target IDs usable for custom sources even when no bundle xref exists.
  mapping$mapping_status[mapping$mapping_status == "unresolved" &
                           mapping$target_id_type %in% c("network_id", "custom", "raw")] <-
    "raw_custom_id"
  if (isTRUE(warn_unmapped)) {
    unresolved_features <- unique(mapping$feature_id[mapping$mapping_status == "unresolved"])
    if (length(unresolved_features)) {
      unresolved_mirna <- unique(mapping$target_id[
        mapping$mapping_status == "unresolved" & types == "MIRNA" &
          grepl("^hsa-(mir|let)-", mapping$target_id, ignore.case = TRUE)
      ])
      if (length(unresolved_mirna)) {
        warning(length(unresolved_features), " model feature(s) could not be resolved by the annotation bundle; ",
                "the input includes miRNA precursor IDs (for example ", unresolved_mirna[[1L]],
                "]); provide a curated precursor-to-mature feature_mapping because automatic ",
                "5p/3p assignment would be ambiguous.", call. = FALSE)
      } else {
        warning(length(unresolved_features), " model feature(s) could not be resolved by the annotation bundle; ",
                "they remain neutral for built-in network sources unless covered by an explicit custom-source ID.",
                call. = FALSE)
      }
    }
  }
  mapping <- mapping[order(match(mapping$feature_id, feature_names)), , drop = FALSE]
  rownames(mapping) <- NULL
  mapping
}

.omicsbag_gene_xrefs_for <- function(bundle, canonical_ids, xref_type) {
  x <- bundle$gene_xref
  x <- x[x$xref_type == xref_type & !x$ambiguous &
           x$canonical_gene_id %in% canonical_ids, , drop = FALSE]
  if (!nrow(x)) return(data.frame(canonical_entity_id = character(), source_id = character()))
  # Prefer explicitly primary cross-references. Human UniProt mappings then
  # prefer the curated HGNC accession over the much larger UniProt isoform/
  # TrEMBL expansion, avoiding artificial dilution of Reactome/SIGNOR coverage.
  pick <- lapply(split(seq_len(nrow(x)), x$canonical_gene_id), function(idx) {
    z <- x[idx, , drop = FALSE]
    if ("is_primary" %in% names(z) && any(z$is_primary, na.rm = TRUE)) {
      return(idx[which(z$is_primary)])
    }
    if (xref_type == "uniprot" && "source" %in% names(z) && any(z$source == "HGNC")) {
      return(idx[which(z$source == "HGNC")])
    }
    idx
  })
  x <- x[unlist(pick, use.names = FALSE), , drop = FALSE]
  unique(data.frame(canonical_entity_id = x$canonical_gene_id,
                    source_id = x$xref_id, stringsAsFactors = FALSE))
}

.omicsbag_source_feature_mapping <- function(mapping, source, bundle,
                                             custom_definition = NULL) {
  source <- .omicsbag_normalize_network_source(source)[1L]
  out <- NULL
  if (source == "TargetScan") {
    mx <- bundle$mirna_xref
    if (!is.null(mx)) {
      x <- mx[mx$xref_type == "targetscan_family",
              c("canonical_mirna_id", "xref_id"), drop = FALSE]
      names(x) <- c("canonical_entity_id", "source_id")
      out <- merge(mapping, x, by = "canonical_entity_id", all.x = FALSE, all.y = FALSE)
    }
  } else if (source %in% c("STRING", "Hetionet")) {
    x <- bundle$genes[, c("canonical_gene_id", "gene_symbol"), drop = FALSE]
    names(x) <- c("canonical_entity_id", "source_id")
    out <- merge(mapping, x, by = "canonical_entity_id", all.x = FALSE, all.y = FALSE)
  } else if (source == "KEGG") {
    x <- .omicsbag_gene_xrefs_for(bundle, mapping$canonical_entity_id, "entrez")
    if (nrow(x)) x$source_id <- paste0("hsa:", x$source_id)
    out <- merge(mapping, x, by = "canonical_entity_id", all.x = FALSE, all.y = FALSE)
  } else if (source %in% c("Reactome", "SIGNOR")) {
    x <- .omicsbag_gene_xrefs_for(bundle, mapping$canonical_entity_id, "uniprot")
    out <- merge(mapping, x, by = "canonical_entity_id", all.x = FALSE, all.y = FALSE)
  } else {
    requested_type <- if (!is.null(custom_definition$id_type)) {
      tolower(gsub("[^A-Za-z0-9]+", "_", as.character(custom_definition$id_type[[1L]])))
    } else "target_id"
    if (requested_type %in% c("target_id", "raw", "network_id", "custom")) {
      out <- mapping
      out$source_id <- out$target_id
    } else {
      direct <- mapping[mapping$target_id_type == requested_type, , drop = FALSE]
      direct$source_id <- direct$target_id
      remaining <- mapping[!mapping$feature_id %in% direct$feature_id &
                             !is.na(mapping$canonical_entity_id), , drop = FALSE]
      if (nrow(remaining) && requested_type %in% unique(bundle$gene_xref$xref_type)) {
        x <- .omicsbag_gene_xrefs_for(bundle, remaining$canonical_entity_id, requested_type)
        remaining <- merge(remaining, x, by = "canonical_entity_id")
      } else remaining <- remaining[FALSE, , drop = FALSE]
      out <- rbind(direct, remaining)
    }
  }
  if (is.null(out) || !nrow(out)) {
    return(data.frame(feature_id = character(), source_id = character(),
                      stringsAsFactors = FALSE))
  }
  out <- out[!is.na(out$source_id) & nzchar(out$source_id), , drop = FALSE]
  unique(out[, c("feature_id", "source_id"), drop = FALSE])
}

.omicsbag_expand_source_mapping <- function(block_features, source_map) {
  rows <- vector("list", length(block_features))
  counter <- 0L
  for (feature in block_features) {
    ids <- unique(source_map$source_id[source_map$feature_id == feature])
    ids <- ids[!is.na(ids) & nzchar(ids)]
    if (!length(ids)) ids <- paste0("__OMICSBAG_UNMAPPED__", feature)
    for (id in ids) {
      counter <- counter + 1L
      rows[[counter]] <- data.frame(
        original_feature = feature,
        expanded_feature = paste0(feature, "__OMICSBAG_MAP_", counter),
        source_id = id, stringsAsFactors = FALSE
      )
    }
  }
  do.call(rbind, rows[seq_len(counter)])
}

.omicsbag_aggregate_mapped_source_result <- function(result, expansion,
                                                     block_features, strength,
                                                     lower, upper) {
  raw_scores <- result$scores[expansion$expanded_feature]
  aggregate_one <- function(feature) {
    vals <- raw_scores[expansion$original_feature == feature]
    vals <- vals[is.finite(vals)]
    if (!length(vals)) return(NA_real_)
    mean(vals)
  }
  scores <- stats::setNames(vapply(block_features, aggregate_one, numeric(1)),
                            block_features)
  mapping_present <- stats::setNames(vapply(block_features, function(feature) {
    any(expansion$original_feature == feature &
          !grepl("^__OMICSBAG_UNMAPPED__", expansion$source_id))
  }, logical(1)), block_features)
  evidence_present <- is.finite(scores)
  rebuilt <- bounded_prior_weights(scores, block_features, strength, lower, upper,
                                   return_report = TRUE)
  report <- result$report
  report$mapping_aggregation <- "mean_across_mapped_targets"
  report$mapping_links <- nrow(expansion)
  report$mapping_features <- length(block_features)
  report$evidence_mapped <- sum(evidence_present)
  report$evidence_coverage <- mean(evidence_present)
  report$id_mapped <- sum(mapping_present)
  report$id_coverage <- mean(mapping_present)
  rebuilt$report <- report
  rebuilt$mapping <- data.frame(
    feature = expansion$original_feature,
    source_id = expansion$source_id,
    mapping_present = mapping_present[expansion$original_feature],
    evidence_present = is.finite(raw_scores),
    source_score_raw = unname(raw_scores),
    source_score_aggregated = unname(scores[expansion$original_feature]),
    prior_weight = unname(rebuilt$weights[expansion$original_feature]),
    stringsAsFactors = FALSE
  )
  rebuilt
}
