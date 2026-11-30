testthat::test_that("PST probabilities stay in the closed unit interval", {
  out <- OmicsBag:::.oob_pst(c(0, 1, 0.5), bootstrap_replicates = 10,
                             total_features = 3)
  testthat::expect_true(all(is.finite(out$pvalue)))
  testthat::expect_true(all(out$pvalue >= 0 & out$pvalue <= 1))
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
