testthat::test_that("OOB PST absorbs machine-level rate spillover", {
  eps_rate <- 1 + 8 * .Machine$double.eps
  out <- OmicsBag:::.oob_pst(c(0 - 8 * .Machine$double.eps, eps_rate, 0.5),
                             bootstrap_replicates = 10,
                             total_features = 3)
  testthat::expect_true(all(out$weighted_selection_rate >= 0 &
                              out$weighted_selection_rate <= 1))
})

testthat::test_that("materially invalid OOB rates still fail", {
  testthat::expect_error(
    OmicsBag:::.oob_pst(1 + 1e-6, bootstrap_replicates = 10,
                        total_features = 1),
    "weighted_selection_rate"
  )
})

testthat::test_that("zero OOB weights fall back to Frequency ranking", {
  testthat::skip_if_not_installed("glmnet")
  testthat::skip_if_not_installed("SummarizedExperiment")
  data("ExpressionData", package = "OmicsBag")
  fit <- NULL
  testthat::expect_warning(
    fit <- OmicsBag::OmicsBag(
      data = ExpressionData,
      outcome = "label",
      family = "binomial",
      aggregation = "oob",
      bootstrap_replicates = 3L,
      oob_min_class = 1000L,
      seed = 1007L
    ),
    "returning ordinary Frequency aggregation"
  )
  testthat::expect_identical(fit$settings$aggregation_requested, "oob")
  testthat::expect_identical(fit$settings$aggregation, "frequency")
  testthat::expect_true(fit$settings$aggregation_fallback_used)
  testthat::expect_identical(
    fit$settings$aggregation_fallback_reason,
    "no_positive_oob_weight"
  )
  testthat::expect_true(all(fit$results$score_type == "frequency"))
})
