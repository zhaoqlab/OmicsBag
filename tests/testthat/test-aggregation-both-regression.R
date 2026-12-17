fit_aggregation_fixture <- function(expr) {
  withCallingHandlers(expr, warning = function(w) {
    if (grepl("^(one multinomial or binomial class has fewer than 8|frequency-PST P-values and adjusted values are exploratory|OOB reliability is low|No CEP elbow point was detected)",
              conditionMessage(w))) invokeRestart("muffleWarning")
  })
}

testthat::test_that("both frequency branch matches standalone frequency metadata", {
  testthat::skip_if_not_installed("glmnet")
  testthat::skip_if_not_installed("SummarizedExperiment")
  set.seed(1002)
  n <- 30L
  x <- matrix(rnorm(n * 4L), nrow = 4L, ncol = n,
              dimnames = list(paste0("f", 1:4), paste0("s", 1:n)))
  y <- as.integer(x[1L, ] + rnorm(n, sd = 0.5) > 0)
  se <- SummarizedExperiment::SummarizedExperiment(
    assays = list(x = x),
    colData = data.frame(y = y)
  )
  bootstrap_indices <- replicate(
    5L, sample.int(n, n, replace = TRUE), simplify = FALSE
  )
  foldid <- rep(1:3, length.out = n)
  common <- list(
    data = se, outcome = "y", family = "binomial",
    bootstrap_replicates = length(bootstrap_indices),
    bootstrap_indices = bootstrap_indices, foldid = foldid,
    selection_method = "PST", aggregation = "frequency",
    learner = OmicsBag::omicsbag_glmnet(alpha = 0.5),
    plot = "none", seed = 1002
  )
  frequency <- fit_aggregation_fixture(do.call(OmicsBag::OmicsBag, common))
  common$aggregation <- "both"
  both <- fit_aggregation_fixture(do.call(OmicsBag::OmicsBag, common))
  both_frequency <- both$frequency
  both_order <- match(frequency$results$feature,
                      both_frequency$results$feature)
  testthat::expect_equal(frequency$results$frequency,
                         both_frequency$results$frequency[both_order])
  testthat::expect_equal(frequency$results$pst_p_value,
                         both_frequency$results$pst_p_value[both_order])
  testthat::expect_equal(frequency$results$pst_p_adjust,
                         both_frequency$results$pst_p_adjust[both_order])
  testthat::expect_identical(frequency$settings$p_value_source,
                             both_frequency$settings$p_value_source)
  testthat::expect_identical(frequency$settings$pst_definition,
                             both_frequency$settings$pst_definition)
  testthat::expect_identical(frequency$settings$selection_method_effective,
                             both_frequency$settings$selection_method_effective)
  keys <- c("pst_calibration", "pst_pi", "pst_bootstrap_replicates",
            "pst_exchangeability_status")
  testthat::expect_equal(both_frequency$settings[keys], frequency$settings[keys])
})

testthat::test_that("empty OOB results retain weighted selection rate", {
  result <- OmicsBag:::.omicsbag_empty_result(
    feature_names = c("a", "b"), aggregation = "oob",
    selection_method = "PST"
  )
  testthat::expect_true("weighted_selection_rate" %in% names(result))
  testthat::expect_true(all(result$weighted_selection_rate == 0))
})

testthat::test_that("both Frequency CEP records its own curve metadata", {
  testthat::skip_if_not_installed("glmnet")
  testthat::skip_if_not_installed("SummarizedExperiment")
  set.seed(1003)
  n <- 36L
  x <- matrix(rnorm(n * 5L), nrow = 5L, ncol = n,
              dimnames = list(paste0("f", 1:5), paste0("s", 1:n)))
  y <- as.integer(x[1L, ] + rnorm(n, sd = 0.4) > 0)
  se <- SummarizedExperiment::SummarizedExperiment(
    assays = list(x = x),
    colData = data.frame(y = y)
  )
  idx <- replicate(6L, sample.int(n, n, replace = TRUE), simplify = FALSE)
  common <- list(
    data = se, outcome = "y", family = "binomial",
    bootstrap_replicates = length(idx), bootstrap_indices = idx,
    foldid = rep(1:3, length.out = n), selection_method = "CEP",
    learner = OmicsBag::omicsbag_glmnet(alpha = 0.5), plot = "none",
    seed = 1003
  )
  standalone <- fit_aggregation_fixture(do.call(OmicsBag::OmicsBag, common))
  common$aggregation <- "both"
  both <- fit_aggregation_fixture(do.call(OmicsBag::OmicsBag, common))$frequency
  testthat::expect_identical(
    both$settings$cep_chosen_elbow_position,
    standalone$settings$cep_chosen_elbow_position
  )
  testthat::expect_identical(
    both$settings$cep_elbow_positions,
    standalone$settings$cep_elbow_positions
  )
  testthat::expect_equal(
    both$settings$kneedle_sensitivity_used,
    standalone$settings$kneedle_sensitivity_used
  )
  testthat::expect_equal(
    both$selection$selected_features,
    standalone$selection$selected_features
  )
})

testthat::test_that("CEP fallback metadata matches between Frequency paths", {
  testthat::skip_if_not_installed("glmnet")
  testthat::skip_if_not_installed("SummarizedExperiment")
  set.seed(1006)
  n <- 40L
  x <- matrix(rnorm(n * 4L), nrow = 4L, ncol = n)
  y <- as.integer(x[1L, ] + rnorm(n, sd = 0.3) > 0)
  se <- SummarizedExperiment::SummarizedExperiment(
    assays = list(x = x), colData = data.frame(y = y)
  )
  idx <- replicate(20L, sample.int(n, n, replace = TRUE), simplify = FALSE)
  common <- list(
    data = se, outcome = "y", family = "binomial",
    bootstrap_replicates = length(idx), bootstrap_indices = idx,
    foldid = rep(1:4, length.out = n), selection_method = "CEP",
    kneedle_sensitivity = 1000, kneedle_auto_relax = FALSE,
    learner = OmicsBag::omicsbag_glmnet(alpha = 0.5), plot = "none",
    seed = 1006
  )
  standalone <- suppressWarnings(
    do.call(OmicsBag::OmicsBag, c(common, list(aggregation = "frequency")))
  )
  both <- suppressWarnings(
    do.call(OmicsBag::OmicsBag, c(common, list(aggregation = "both")))
  )$frequency
  keys <- c(
    "selection_method_requested", "selection_method_effective",
    "cutoff_fallback_used", "cutoff_fallback_method",
    "cutoff_fallback_reason", "cep_status", "cep_failure_reason",
    "cep_elbow_positions", "cep_chosen_elbow_position", "cep_score_cutoff",
    "kneedle_sensitivity_used", "cep_panel_size",
    "frequency_pst_inference_status", "p_value_source", "inference_status"
  )
  testthat::expect_identical(
    standalone$settings[keys], both$settings[keys]
  )
  testthat::expect_true(standalone$settings$cutoff_fallback_used)
})

testthat::test_that("both Frequency handles an all-zero score curve", {
  universe <- c("f1", "f2", "f3")
  fit <- structure(
    list(
      scores = list(frequency = stats::setNames(c(0L, 0L, 0L), universe)),
      settings = list(
        valid_fit_count = 10L,
        include_zero_features = TRUE
      )
    ),
    class = c("omicsbag_fit", "list")
  )
  testthat::expect_warning(
    out <- OmicsBag:::.omicsbag_frequency_view_from_oob(
      fit, selection_method_requested = "CEP"
    ), "No positive Frequency score was available for CEP"
  )
  testthat::expect_true(out$settings$cutoff_fallback_used)
  testthat::expect_identical(
    out$settings$cutoff_fallback_reason,
    "CEP_no_elbow_empty_score_curve"
  )
  testthat::expect_identical(
    out$settings$p_value_source,
    "frequency_pst_fallback_empty"
  )
  testthat::expect_true(is.na(out$settings$kneedle_sensitivity_used))
  testthat::expect_equal(out$results$frequency, c(0L, 0L, 0L))
})


testthat::test_that("Frequency PST uses its own diagnostics in a shared fit", {
  counts <- c(a = 10L, b = 2L, c = 0L)
  fit <- structure(list(
    scores = list(frequency = counts),
    settings = list(
      valid_fit_count = 10L, include_zero_features = TRUE,
      nonuniform_feature_prior = TRUE,
      pst_calibration = "half_up_equivalent_count_binomial",
      pst_pi = 0.1, pst_bootstrap_replicates = 99L,
      pst_exchangeability_status = "not_applicable",
      oob_valid_rate = 0.2, oob_reliability_warning = TRUE,
      model_size_oob_weight_spearman = 0.8,
      model_size_oob_weight_pearson = 0.9,
      performance_status = "caution_low_oob_reliability"
    ),
    status = list(performance = "caution_low_oob_reliability"),
    bootstrap = list(summary = data.frame(oob_valid = c(TRUE, FALSE)))
  ), class = c("omicsbag_fit", "list"))
  out <- OmicsBag:::.omicsbag_frequency_view_from_oob(fit, "PST")
  testthat::expect_equal(out$settings$pst_pi, 0.6)
  testthat::expect_identical(out$settings$pst_calibration, "binomial_selection_count")
  testthat::expect_identical(out$settings$pst_bootstrap_replicates, 10L)
  testthat::expect_identical(out$settings$pst_exchangeability_status,
    "likely_violated_by_nonuniform_feature_preference")
  testthat::expect_identical(out$settings$oob_reliability_warning, FALSE)
  testthat::expect_true(is.na(out$settings$oob_valid_rate))
  testthat::expect_true(is.na(out$settings$model_size_oob_weight_spearman))
  testthat::expect_true(is.na(out$settings$model_size_oob_weight_pearson))
  testthat::expect_identical(out$status$performance, "no_known_internal_performance_warning")
  testthat::expect_identical(out$bootstrap, fit$bootstrap)
  testthat::expect_identical(fit$settings$pst_pi, 0.1)
  testthat::expect_equal(out$results$pst_p_value,
    stats::pbinom(c(10, 2, 0) - 1L, size = 10L, prob = 0.6, lower.tail = FALSE))
  fit$settings$performance_status <- "exploratory_supervised_filter_not_nested_within_inner_cv"
  filtered <- OmicsBag:::.omicsbag_frequency_view_from_oob(fit, "PST")
  testthat::expect_identical(filtered$status$performance, fit$settings$performance_status)
})

testthat::test_that("empty Frequency CEP fallback replaces OOB PST diagnostics", {
  fit <- structure(list(
    scores = list(frequency = c(a = 0L, b = 0L)),
    settings = list(valid_fit_count = 10L, pst_pi = 0.9,
                    pst_calibration = "half_up_equivalent_count_binomial",
                    nonuniform_feature_prior = FALSE)
  ), class = c("omicsbag_fit", "list"))
  out <- suppressWarnings(OmicsBag:::.omicsbag_frequency_view_from_oob(fit, "CEP"))
  testthat::expect_identical(out$settings$selection_method_effective, "PST")
  testthat::expect_equal(out$settings$pst_pi, 0)
  testthat::expect_identical(out$settings$pst_calibration, "binomial_selection_count")
  testthat::expect_identical(out$settings$pst_exchangeability_status,
    "shared_null_selection_probability_assumed_not_verified")
})

testthat::test_that("aggregation both tolerates an empty frequency panel", {
  fit <- list(
    scores = list(frequency = stats::setNames(c(0, 0), c("A", "B"))),
    settings = list(valid_fit_count = 5L, include_zero_features = FALSE,
                    kneedle_sensitivity = 10, kneedle_auto_relax = TRUE,
                    kneedle_relax_factor = 0.5,
                    kneedle_min_sensitivity = 0.1)
  )
  class(fit) <- "omicsbag_fit"
  out <- OmicsBag:::.omicsbag_frequency_view_from_oob(
    fit, selection_method_requested = "PST"
  )
  testthat::expect_true(inherits(out, "omicsbag_fit"))
})
