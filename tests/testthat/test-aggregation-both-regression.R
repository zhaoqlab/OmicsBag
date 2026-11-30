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
  frequency <- do.call(OmicsBag::OmicsBag, common)
  common$aggregation <- "both"
  both <- do.call(OmicsBag::OmicsBag, common)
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
  standalone <- do.call(OmicsBag::OmicsBag, common)
  common$aggregation <- "both"
  both <- do.call(OmicsBag::OmicsBag, common)$frequency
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
  out <- OmicsBag:::.omicsbag_frequency_view_from_oob(
    fit, selection_method_requested = "CEP"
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
