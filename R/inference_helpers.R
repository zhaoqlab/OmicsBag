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

# Probability matrices need the same element-wise boundary guard while also
# preserving the row-simplex contract required by multinomial learners.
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

  # q is a continuous OOB-weighted selection rate, whereas the original PST
  # operates on integer bootstrap selection counts. Use an explicit half-up
  # nearest-integer rule rather than R's ties-to-even round(), then clamp to
  # the valid count range as a defensive guard. This is a discretization rule,
  # not an additional statistical approximation beyond mapping q to C*.
  equivalent_count <- as.integer(
    pmin(
      bootstrap_replicates,
      pmax(0, floor(bootstrap_replicates * q + 0.5))
    )
  )

  # Use the exact same binomial PST implementation as ordinary frequency PST.
  # This is intentionally based on the rounded equivalent counts, so both the
  # observed counts and the shared null probability pi are defined on the same
  # actual-bootstrap count scale. Keeping one implementation prevents the
  # frequency and OOB-weighted PST paths from drifting apart again.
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
