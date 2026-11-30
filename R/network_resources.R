# Optional network-data package discovery.
#
# Network scoring stays in OmicsBag. Versioned public resources are supplied
# by the optional OmicsBagNetworkData package, so the core package remains small.

.omicsbag_network_data_root <- function() {
  if (!requireNamespace("OmicsBagNetworkData", quietly = TRUE)) return("")
  getter <- tryCatch(
    getExportedValue("OmicsBagNetworkData", "omicsbag_network_data_path"),
    error = function(e) NULL
  )
  if (!is.function(getter)) return("")
  path <- tryCatch(getter(), error = function(e) "")
  if (!is.character(path) || length(path) != 1L || is.na(path) ||
      !nzchar(path) || !dir.exists(path)) return("")
  normalizePath(path, winslash = "/", mustWork = TRUE)
}

.omicsbag_precomputed_prior_file <- function(source) {
  file_name <- if (identical(source, "TargetScan")) {
    "TargetScan_mirna_score.tsv.gz"
  } else paste0(source, "_gene_score.tsv.gz")
  path <- system.file("extdata", "prior_cache", "human", file_name,
                     package = "OmicsBagNetworkData")
  if (nzchar(path) && file.exists(path)) path else ""
}

.omicsbag_bundled_network_status <- function() {
  sources <- unname(.OMICS_NETWORK_SOURCE_ALIASES)
  root <- .omicsbag_network_data_root()
  paths <- if (nzchar(root)) file.path(root, sources) else rep(NA_character_, length(sources))
  bundled <- !is.na(paths) & dir.exists(paths)
  usable <- bundled
  reason <- ifelse(bundled, "usable", "not_bundled")

  # TargetScan count/PCT tables are useful for family identity but cannot be
  # scored. Accept either the target-level context++ layout or the v8
  # site-level layout, which is aggregated through miR_Family_Info.txt.
  targetscan <- which(sources == "TargetScan" & bundled)
  if (length(targetscan)) {
    files <- list.files(paths[targetscan],
                        pattern = "(Predicted_Targets_Context_Scores|Predicted_Targets_Info).*\\.txt(\\.gz)?$",
                        full.names = TRUE, ignore.case = TRUE)
    valid <- FALSE
    for (file in files) {
      con <- if (grepl("\\.gz$", file, ignore.case = TRUE)) gzfile(file, "rt") else base::file(file, "rt")
      header <- tryCatch(utils::read.delim(con, nrows = 0L, check.names = FALSE,
                                            stringsAsFactors = FALSE), error = function(e) NULL)
      close(con)
      target_level_score <- any(tolower(names(header)) %in% tolower(c(
        "Cumulative weighted context++ score", "Total context++ score",
        "Total weighted context++ score", "Cumulative context++ score"
      )))
      v8_site_score <- all(c("Gene Symbol", "miRNA",
                             "weighted context++ score") %in% names(header)) &&
        length(list.files(paths[targetscan], pattern = "^miR_Family_Info\\.txt(\\.gz)?$",
                          ignore.case = TRUE)) > 0L
      if (!is.null(header) && (target_level_score || v8_site_score)) {
        valid <- TRUE
        break
      }
    }
    if (!valid) {
      usable[targetscan] <- FALSE
      reason[targetscan] <- "missing_target_level_context_score"
    }
  }
  data.frame(source = sources, bundled = bundled, usable = usable,
             reason = reason, path = ifelse(bundled, paths, NA_character_),
             stringsAsFactors = FALSE)
}

.omicsbag_builtin_network_snapshots <- function() {
  status <- .omicsbag_bundled_network_status()
  keep <- status$bundled & status$usable
  if (!any(keep)) return(list())
  out <- as.list(status$path[keep])
  names(out) <- status$source[keep]
  out
}

#' Inspect optional OmicsBag human network resources
#'
#' OmicsBag's built-in scoring algorithms do not require network files to be
#' embedded in the core package. If `OmicsBagNetworkData` is installed,
#' `network_prior = "auto"` discovers its versioned public human snapshots when
#' `network_snapshots = NULL`. Explicit user directories always take priority.
#'
#' @return A data.frame with one row per built-in source and columns `source`,
#'   `bundled`, `usable`, `reason`, and `path`. Hetionet availability does not remove the requirement
#'   for an explicit disease node ID.
#' @export
omicsbag_network_resources <- function() {
  .omicsbag_bundled_network_status()
}
