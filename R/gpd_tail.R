# Internal bounded-tail GPD helpers used by .omicsbag_gpd_tail_pvalue.

# Stable one-parameter bounded-tail GPD Anderson-Darling objective.

.validate_gpd_exceedances <- function(X) {
  if (!is.numeric(X) || !length(X) || any(!is.finite(X)) || any(X <= 0)) {
    stop("X must be a non-empty numeric vector of finite strictly positive values.")
  }
  sort(as.numeric(X))
}

.bounded_gpd_log_survival_sorted <- function(theta, X) {
  if (!is.numeric(theta) || length(theta) != 1L || !is.finite(theta) || theta < 0 ||
      theta * max(X) >= 1) return(rep(NaN, length(X)))
  if (theta <= sqrt(.Machine$double.eps) / max(X)) return(-X / mean(X))
  sumlog <- sum(log1p(-theta * X))
  (-length(X) / sumlog) * log1p(-theta * X)
}

.bounded_gpd_ad_objective <- function(theta, X) {
  log_survival <- .bounded_gpd_log_survival_sorted(theta, X)
  if (any(!is.finite(log_survival))) return(Inf)
  log_f <- log(-expm1(log_survival))
  if (any(!is.finite(log_f))) return(Inf)
  n <- length(X)
  idx <- seq_len(n)
  -n - mean((2 * idx - 1) * log_f + (2 * n + 1 - 2 * idx) * log_survival)
}

# Deterministic bounded-tail GPD Anderson--Darling fit.
.fit_bounded_gpd_ad <- function(X, tol = 1e-8) {
  X <- .validate_gpd_exceedances(X)
  if (!is.numeric(tol) || length(tol) != 1L || !is.finite(tol) || tol <= 0) {
    stop("tol must be one finite positive number.")
  }
  upper <- (1 - sqrt(.Machine$double.eps)) / max(X)
  fit <- tryCatch(stats::optimize(function(theta) .bounded_gpd_ad_objective(theta, X), interval = c(0, upper),
                                  tol = tol), error = function(e) e)
  if (inherits(fit, "error") || !is.finite(fit$objective) || !is.finite(fit$minimum)) {
    stop("Bounded-tail GPD optimization failed: ", if (inherits(fit, "error")) conditionMessage(fit) else "non-finite objective.")
  }
  objective_at_zero <- .bounded_gpd_ad_objective(0, X)
  theta <- fit$minimum
  objective <- fit$objective
  at_lower_bound <- FALSE
  if (is.finite(objective_at_zero) && objective_at_zero <= objective + tol) {
    theta <- 0
    objective <- objective_at_zero
    at_lower_bound <- TRUE
  }
  at_upper_bound <- !at_lower_bound && theta >= upper - tol
  output <- list(theta = theta, objective = objective, converged = TRUE,
                 method = "Brent optimize", lower = 0, upper = upper,
                 at_lower_bound = at_lower_bound,
                 at_upper_bound = at_upper_bound, n = length(X))
  output
}

# Internal POT availability check used by the GPD tail path.
.require_pot <- function() {
  if (!requireNamespace("POT", quietly = TRUE)) {
    stop("The optional package 'POT' is required for fitting_method = 'mle'.",
         call. = FALSE)
  }
}

.validate_gpd_tail_inputs <- function(X, x0, fit_cutoff, when_to_fit) {
  if (!is.numeric(X) || !length(X) || any(!is.finite(X))) {
    stop("X must be a non-empty finite numeric vector", call. = FALSE)
  }
  if (!is.numeric(x0) || length(x0) != 1L || !is.finite(x0)) {
    stop("x0 must be one finite numeric value", call. = FALSE)
  }
  values <- c(fit_cutoff = fit_cutoff, when_to_fit = when_to_fit)
  if (any(!is.finite(values)) || any(values <= 0 | values >= 1)) {
    stop("fit_cutoff and when_to_fit must be finite values in (0, 1)",
         call. = FALSE)
  }
  invisible(TRUE)
}

.empirical_permutation_p <- function(X, x0) {
  (sum(X >= x0) + 1) / (length(X) + 1)
}

.gpd_empirical_result <- function(X, x0, fallback = FALSE,
                                       reason = "not_applicable",
                                       warning_mode = "individual",
                                       bootstrap_valid = NA_integer_,
                                       bootstrap_required = NA_integer_) {
  p <- .empirical_permutation_p(X, x0)
  attr(p, "gpd_fallback") <- isTRUE(fallback)
  attr(p, "gpd_fallback_reason") <- reason
  attr(p, "gpd_used") <- FALSE
  attr(p, "gpd_bootstrap_valid") <- as.integer(bootstrap_valid)[1L]
  attr(p, "gpd_bootstrap_required") <- as.integer(bootstrap_required)[1L]
  if (isTRUE(fallback) && identical(warning_mode, "individual")) {
    warning("GPD tail fitting was not used successfully; returning the empirical permutation P-value.",
            call. = FALSE)
  }
  p
}

# Convert the bounded-tail theta parameter to POT's conventional GPD
# parameterization.  POT uses xi <= 0 for a bounded upper endpoint; the CDF
# implementation below uses k = -xi >= 0.
.bounded_ad_gpd_parameters <- function(exceedances) {
  exceedances <- .validate_gpd_exceedances(exceedances)
  fit <- .fit_bounded_gpd_ad(exceedances)
  theta <- fit$theta
  near_zero <- theta <= sqrt(.Machine$double.eps) / max(exceedances)
  if (near_zero) {
    return(c(shape = 0, scale = mean(exceedances)))
  }
  bounded_shape <- -mean(log1p(-theta * exceedances))
  scale <- bounded_shape / theta
  if (!is.finite(bounded_shape) || !is.finite(scale) || scale <= 0) {
    stop("The bounded-AD GPD parameter conversion produced an invalid scale.", call. = FALSE)
  }
  c(shape = -bounded_shape, scale = scale)
}

.fit_gpd_parameters <- function(X, threshold, fitting_method) {
  if (identical(fitting_method, "bounded_ad")) {
    # The bounded-AD fit is defined only for positive observations. Fit the GPD to the
    # positive threshold exceedances, never to the raw permutation vector.
    exceedances <- X[X > threshold] - threshold
    return(.bounded_ad_gpd_parameters(exceedances))
  }
  .require_pot()
  params <- POT::fitgpd(X, threshold, fitting_method)$param
  c(shape = unname(params[["shape"]]), scale = unname(params[["scale"]]))
}

.gpd_cdf <- function(z, scale, k) {
  if (!is.finite(scale) || scale <= 0 || !is.finite(k) ||
      any(!is.finite(z)) || any(z < 0)) return(rep(NA_real_, length(z)))
  if (abs(k) < 1e-8) return(pmin(pmax(-expm1(-z / scale), 0), 1))
  base <- 1 - k * z / scale
  if (any(base <= 0)) return(rep(NA_real_, length(z)))
  pmin(pmax(-expm1(log(base) / k), 0), 1)
}

.gpd_log_survival <- function(z, scale, k) {
  if (!is.finite(scale) || scale <= 0 || !is.finite(k) ||
      any(!is.finite(z)) || any(z < 0)) return(rep(NA_real_, length(z)))
  if (abs(k) < 1e-8) return(-z / scale)
  base <- 1 - k * z / scale
  if (any(base <= 0)) return(rep(NA_real_, length(z)))
  log1p(-k * z / scale) / k
}

.gpd_ad_statistic <- function(X, threshold, k, scale) {
  z <- sort(X[X > threshold] - threshold)
  fitted <- .gpd_cdf(z, scale, k)
  if (!length(fitted) || any(!is.finite(fitted))) return(NA_real_)
  fitted <- pmin(pmax(fitted, .Machine$double.eps), 1 - .Machine$double.eps)
  n <- length(fitted)
  index <- seq_len(n)
  a2 <- -n - mean((2 * index - 1) * log(fitted) +
                    (2 * n + 1 - 2 * index) * log1p(-fitted))
  if (n <= 5L) a2 <- a2 * (1 + 0.75 / n + 2.25 / n^2)
  if (!is.finite(a2)) NA_real_ else a2
}

.rgpd_bounded <- function(n, scale, k) {
  survival_u <- stats::runif(n)
  if (abs(k) < 1e-8) return(-scale * log(survival_u))
  scale / k * (1 - survival_u^k)
}

.gpd_ad_pvalue <- function(X, threshold, k, scale, fitting_method,
                            bootstrap_replicates) {
  observed_a2 <- .gpd_ad_statistic(X, threshold, k, scale)
  exceedance_count <- sum(X > threshold)
  if (!is.finite(observed_a2) || exceedance_count < 1L) return(NA_real_)
  simulated_a2 <- rep(NA_real_, bootstrap_replicates)
  for (b in seq_len(bootstrap_replicates)) {
    simulated_exceedances <- .rgpd_bounded(exceedance_count, scale, k)
    simulated_params <- tryCatch(
      .fit_gpd_parameters(simulated_exceedances, 0, fitting_method),
      error = function(e) NULL
    )
    if (is.null(simulated_params)) next
    simulated_k <- -as.numeric(simulated_params[["shape"]])
    simulated_scale <- as.numeric(simulated_params[["scale"]])
    simulated_a2[[b]] <- .gpd_ad_statistic(
      simulated_exceedances, 0, simulated_k, simulated_scale
    )
  }
  simulated_a2 <- simulated_a2[is.finite(simulated_a2)]
  required_valid <- max(100L, as.integer(ceiling(0.8 * bootstrap_replicates)))
  valid_count <- length(simulated_a2)
  if (valid_count < required_valid) {
    out <- NA_real_
    attr(out, "gpd_bootstrap_valid") <- as.integer(valid_count)
    attr(out, "gpd_bootstrap_required") <- as.integer(required_valid)
    return(out)
  }
  out <- (1 + sum(simulated_a2 >= observed_a2)) / (valid_count + 1)
  attr(out, "gpd_bootstrap_valid") <- as.integer(valid_count)
  attr(out, "gpd_bootstrap_required") <- as.integer(required_valid)
  out
}

# Experimental GPD tail approximation used internally by PERT.
# Empirical outcome permutation remains the primary inference path.
.omicsbag_gpd_tail_pvalue <- function(X, x0, fitting_method = "mle",
                            fit_cutoff = 0.05, when_to_fit = 0.05,
                            min_exceedances = 20L, bootstrap_replicates = 200L,
                            warning_mode = c("individual", "none"), seed = NULL) {
  fitting_method <- match.arg(fitting_method, c("mle", "bounded_ad"))
  warning_mode <- match.arg(warning_mode)
  .validate_gpd_tail_inputs(X, x0, fit_cutoff, when_to_fit)
  if (!is.numeric(min_exceedances) || length(min_exceedances) != 1L ||
      !is.finite(min_exceedances) || min_exceedances < 2 ||
      min_exceedances != as.integer(min_exceedances)) {
    stop("min_exceedances must be an integer of at least 2.", call. = FALSE)
  }
  if (!is.numeric(bootstrap_replicates) || length(bootstrap_replicates) != 1L ||
      !is.finite(bootstrap_replicates) || bootstrap_replicates < 100 ||
      bootstrap_replicates != as.integer(bootstrap_replicates)) {
    stop("bootstrap_replicates must be an integer of at least 100.", call. = FALSE)
  }
  seed <- .validate_omicsbag_seed(seed)
  if (!is.null(seed)) {
    had_seed <- exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)
    old_seed <- if (had_seed) get(".Random.seed", envir = .GlobalEnv) else NULL
    set.seed(as.integer(seed))
    on.exit({
      if (had_seed) assign(".Random.seed", old_seed, envir = .GlobalEnv)
      else if (exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE))
        rm(".Random.seed", envir = .GlobalEnv)
    }, add = TRUE)
  }
  X <- sort(as.numeric(X))

  # Frequency permutations are discrete and ties are part of the inclusive
  # tail definition. Do not fit a continuous GPD tail through a tied observed
  # value, because that would estimate P(X > x0) instead of P(X >= x0).
  if (any(X == x0)) {
    return(.gpd_empirical_result(
      X, x0, fallback = TRUE,
      reason = "discrete_tie_at_observed",
      warning_mode = warning_mode
    ))
  }
  if (mean(X >= x0) >= when_to_fit) {
    return(.gpd_empirical_result(X, x0, warning_mode = warning_mode))
  }
  if (identical(fitting_method, "mle")) .require_pot()

  # Use one deterministic fixed-tail-size rule.
  n <- length(X)
  target_exceedances <- max(
    as.integer(min_exceedances),
    as.integer(floor(n * when_to_fit / 2))
  )
  if (target_exceedances >= n ||
      target_exceedances / n >= when_to_fit) {
    return(.gpd_empirical_result(
      X, x0, fallback = TRUE,
      reason = "insufficient_sample_for_fixed_threshold",
      warning_mode = warning_mode
    ))
  }

  position <- n - target_exceedances
  threshold <- mean(X[c(position, position + 1L)])
  exceedance_count <- sum(X > threshold)
  if (!is.finite(threshold) || threshold >= x0 ||
      exceedance_count < min_exceedances ||
      exceedance_count / n >= when_to_fit) {
    return(.gpd_empirical_result(
      X, x0, fallback = TRUE,
      reason = "fixed_threshold_has_invalid_tail_support",
      warning_mode = warning_mode
    ))
  }

  params <- tryCatch(
    .fit_gpd_parameters(X, threshold, fitting_method),
    error = function(e) NULL
  )
  if (is.null(params) || !all(c("shape", "scale") %in% names(params))) {
    return(.gpd_empirical_result(
      X, x0, fallback = TRUE, reason = "gpd_fit_failed",
      warning_mode = warning_mode
    ))
  }
  shape <- as.numeric(params[["shape"]])
  scale <- as.numeric(params[["scale"]])
  k <- -shape
  z0 <- x0 - threshold
  if (!is.finite(k) || !is.finite(scale) || scale <= 0 || z0 <= 0 ||
      (k > 1e-8 && z0 >= scale / k)) {
    return(.gpd_empirical_result(
      X, x0, fallback = TRUE, reason = "gpd_parameter_range_failed",
      warning_mode = warning_mode
    ))
  }

  ad_p <- .gpd_ad_pvalue(
    X, threshold, k, scale, fitting_method, as.integer(bootstrap_replicates)
  )
  bootstrap_valid <- attr(ad_p, "gpd_bootstrap_valid")
  bootstrap_required <- attr(ad_p, "gpd_bootstrap_required")
  if (!is.finite(ad_p)) {
    return(.gpd_empirical_result(
      X, x0, fallback = TRUE, reason = "insufficient_valid_ad_bootstrap",
      warning_mode = warning_mode, bootstrap_valid = bootstrap_valid,
      bootstrap_required = bootstrap_required
    ))
  }
  if (ad_p <= fit_cutoff) {
    return(.gpd_empirical_result(
      X, x0, fallback = TRUE, reason = "gpd_goodness_of_fit_failed",
      warning_mode = warning_mode, bootstrap_valid = bootstrap_valid,
      bootstrap_required = bootstrap_required
    ))
  }
  log_tail_probability <- .gpd_log_survival(z0, scale, k)
  log_p <- log(exceedance_count / n) + log_tail_probability
  p <- exp(max(log_p, log(.Machine$double.xmin)))
  if (length(p) != 1L || !is.finite(p) || p <= 0 || p > 1) {
    return(.gpd_empirical_result(
      X, x0, fallback = TRUE, reason = "invalid_tail_probability",
      warning_mode = warning_mode
    ))
  }
  attr(p, "gpd_fallback") <- FALSE
  attr(p, "gpd_fallback_reason") <- "not_applicable"
  attr(p, "gpd_used") <- TRUE
  attr(p, "gpd_threshold_method") <- "fixed_tail_size"
  attr(p, "gpd_threshold") <- threshold
  attr(p, "gpd_target_exceedances") <- target_exceedances
  attr(p, "gpd_exceedance_count") <- exceedance_count
  attr(p, "gpd_shape") <- shape
  attr(p, "gpd_scale") <- scale
  attr(p, "gpd_ad_pvalue") <- as.numeric(ad_p)
  attr(p, "gpd_bootstrap_valid") <- as.integer(bootstrap_valid)
  attr(p, "gpd_bootstrap_required") <- as.integer(bootstrap_required)
  p
}
