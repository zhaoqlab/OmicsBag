.clamp_probability <- function(x, name = "probability") {
  x <- as.numeric(x)
  if (!length(x)) return(x)
  if (any(!is.finite(x))) {
    stop(name, " contains non-finite values.", call. = FALSE)
  }
  tol <- 64 * .Machine$double.eps * max(1, max(abs(x)))
  if (any(x < -tol | x > 1 + tol)) {
    stop(name, " is outside [0, 1] beyond numerical tolerance.", call. = FALSE)
  }
  pmin(pmax(x, 0), 1)
}

# Validate probability bounds and multinomial row sums.
.clamp_probability_matrix <- function(x, name = "probability matrix") {
  x <- as.matrix(x)
  if (!length(x)) return(x)
  if (!is.numeric(x) || any(!is.finite(x))) {
    stop(name, " contains non-finite or non-numeric values.", call. = FALSE)
  }
  tol <- 64 * .Machine$double.eps * max(1, max(abs(x)))
  if (any(x < -tol | x > 1 + tol)) {
    stop(name, " contains values outside [0, 1] beyond numerical tolerance.",
         call. = FALSE)
  }
  x <- pmin(pmax(x, 0), 1)
  row_total <- rowSums(x)
  if (any(!is.finite(row_total) | row_total <= 0) ||
      any(abs(row_total - 1) > 1e-6)) {
    stop(name, " rows do not form valid probability simplices.", call. = FALSE)
  }
  x <- pmax(x, 1e-15)
  x / rowSums(x)
}

# OOB Binomial PST using half-up equivalent bootstrap counts.
#
# OOB voting first produces a weighted selection rate q_j in [0, 1]. To retain
# the original OmicsBag/RRLASSO-style PST operator, q_j is mapped back to an
# equivalent count on the actual valid-bootstrap scale using a fixed half-up rule:
# C*_j = min(B, max(0, floor(B * q_j + 0.5))).
# The common null selection probability is estimated exactly as in
# .omicsbag_pst_estimation(), and the inclusive right-tail Binomial(B, pi) probability
# is used; no effective-bootstrap-size approximation is involved.
.oob_pst <- function(weighted_selection_rate, bootstrap_replicates,
                                   total_features) {
  bootstrap_replicates <- .validate_omicsbag_integer(
    bootstrap_replicates, "bootstrap_replicates"
  )
  total_features <- .validate_omicsbag_integer(total_features, "total_features")
  q <- .clamp_probability(weighted_selection_rate,
                          name = "weighted_selection_rate")
  if (total_features < length(q)) {
    stop("total_features cannot be smaller than the number of supplied rates",
         call. = FALSE)
  }

  # Convert weighted rates to half-up counts bounded by the number of valid fits.
  equivalent_count <- as.integer(
    pmin(
      bootstrap_replicates,
      pmax(0, floor(bootstrap_replicates * q + 0.5))
    )
  )

  # Estimate the common null probability from the rounded equivalent counts.
  pst <- .omicsbag_pst_estimation(
    res.df = data.frame(Frequency = equivalent_count),
    bootN = bootstrap_replicates,
    total_features = total_features
  )

  list(
    pvalue = as.numeric(pst$pvalue),
    pi = as.numeric(pst$pi),
    weighted_selection_rate = q,
    equivalent_count = equivalent_count,
    bootstrap_replicates = bootstrap_replicates,
    calibration = "half_up_binomial_pst_on_oob_equivalent_counts",
    null_model = "shared_pi_estimated_from_oob_equivalent_selection_counts"
  )
}
