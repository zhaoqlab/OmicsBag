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
  seen <- character()
  fit <- withCallingHandlers(OmicsBag::OmicsBag(
    data = ExpressionData, outcome = "label", family = "binomial",
    aggregation = "oob", bootstrap_replicates = 3L,
    oob_min_class = 1000L, seed = 1007L
  ), warning = function(w) {
    msg <- conditionMessage(w)
    if (grepl("^The expected OOB sample size|returning ordinary Frequency aggregation", msg)) {
      seen <<- c(seen, msg)
      invokeRestart("muffleWarning")
    }
  })
  testthat::expect_true(any(grepl("^The expected OOB sample size", seen)))
  testthat::expect_true(any(grepl("returning ordinary Frequency aggregation", seen)))
  testthat::expect_identical(fit$settings$aggregation_requested, "oob")
  testthat::expect_identical(fit$settings$aggregation, "frequency")
  testthat::expect_true(fit$settings$aggregation_fallback_used)
  testthat::expect_identical(
    fit$settings$aggregation_fallback_reason,
    "no_positive_oob_weight"
  )
  testthat::expect_true(all(fit$results$score_type == "frequency"))
})

testthat::test_that("both OOB rate outputs use the valid fit count", {
  set.seed(172)
  n <- 64L
  x <- matrix(rnorm(4L * n), nrow = 4L,
              dimnames = list(paste0("f", 1:4), paste0("s", seq_len(n))))
  y <- 4 * x[1, ] + rnorm(n, sd = 0.1)
  se <- SummarizedExperiment::SummarizedExperiment(
    assays = list(x = x), colData = data.frame(y = y, row.names = colnames(x))
  )
  draws <- list(rep(1:32, 2), rep(33:64, 2), rep(1L, n))
  fit <- OmicsBag::OmicsBag(
    se, outcome = "y", family = "gaussian", aggregation = "oob",
    selection_method = "PST", bootstrap_indices = draws,
    bootstrap_replicates = length(draws), seed = 172
  )
  testthat::expect_equal(sum(fit$bootstrap$summary$valid_fit), 2)
  testthat::expect_identical(fit$settings$aggregation, "oob")
  testthat::expect_true(any(fit$bootstrap$summary$oob_weight > 0))
  testthat::expect_true(any(fit$results$weighted_selection_rate > 0))
  testthat::expect_equal(
    unname(fit$scores$oob_selection_rate[fit$results$feature]),
    fit$results$weighted_selection_rate
  )
})

testthat::test_that("the private probability clamp handles only numerical spillover", {
  x <- OmicsBag:::.clamp_probability(c(-8 * .Machine$double.eps,
                                       1 + 8 * .Machine$double.eps),
                                      name = "test probability")
  testthat::expect_equal(x, c(0, 1))
  testthat::expect_error(
    OmicsBag:::.clamp_probability(1 + 1e-6, name = "test probability"),
    "outside \\[0, 1\\]"
  )
})
