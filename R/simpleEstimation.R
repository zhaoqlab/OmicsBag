# Internal PST calculation derived from the RRLASSO-style binomial tail.
# Its implementation is deliberately private; users select PST through
# OmicsBag(selection_method = "PST").
.omicsbag_pst_estimation <- function(res.df, bootN, total_features) {
  bootN <- .validate_omicsbag_integer(bootN, "bootN")
  total_features <- .validate_omicsbag_integer(
    total_features, "total_features"
  )
  if (!is.data.frame(res.df) || !"Frequency" %in% names(res.df) ||
      !is.numeric(res.df$Frequency) || any(!is.finite(res.df$Frequency)) ||
      any(res.df$Frequency < 0 | res.df$Frequency > bootN) ||
      any(res.df$Frequency != as.integer(res.df$Frequency))) {
    stop("res.df$Frequency must contain integer counts between 0 and bootN")
  }
  if (total_features < nrow(res.df)) {
    stop("total_features cannot be smaller than nrow(res.df)")
  }
  active_features <- sum(res.df$Frequency > 0)
  pin <- if (active_features > 0L) {
    sum(res.df$Frequency) / (bootN * active_features)
  } else {
    0
  }
  # P(X >= observed) is the inclusive right-tail probability.
  pvalue.list <- stats::pbinom(
    q = res.df$Frequency - 1L,
    size = bootN,
    prob = pin,
    lower.tail = FALSE
  )
  # Guard only floating-point spillover from the probability calculation;
  # the statistical definition remains the inclusive binomial right tail.
  pvalue.list <- .clamp_probability(pvalue.list, name = "PST p-value")
  return(list(pvalue=pvalue.list,pi=pin))
}
