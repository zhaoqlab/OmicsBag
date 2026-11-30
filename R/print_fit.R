#' @export
print.omicsbag_fit <- function(x, ...) {
  `%or%` <- function(left, right) if (is.null(left)) right else left
  settings <- x$settings %or% list()
  selection <- x$selection %or% list()
  cat("<omicsbag_fit>\n")
  cat("  family: ", settings$family %or% "unknown", "\n", sep = "")
  cat("  aggregation: ", settings$aggregation %or% "unknown", "\n", sep = "")
  cat("  bootstrap replicates: ", settings$bootstrap_replicates %or% "unknown",
      " (valid: ", settings$valid_fit_count %or% "unknown", ")\n", sep = "")
  if (length(selection)) {
    cat("  selection: ", selection$effective_method %or% selection$method %or% "unknown",
        "; selected features: ", selection$panel_size %or% 0L, "\n", sep = "")
  } else {
    cat("  selected features: ", nrow(x$results %or% data.frame()), "\n", sep = "")
  }
  cat("  Use omicsbag_selected_features(fit) to extract the panel.\n")
  invisible(x)
}
