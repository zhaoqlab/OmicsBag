testthat::test_that("OOB PST uses half-up equivalent counts", {
  out <- getFromNamespace(".oob_pst", "OmicsBag")(
    weighted_selection_rate = c(0.649, 0.650, 0.750, 0.850),
    bootstrap_replicates = 10,
    total_features = 4
  )
  testthat::expect_identical(out$equivalent_count, c(6L, 7L, 8L, 9L))
})

testthat::test_that("OOB PST is bounded to the actual bootstrap scale", {
  out <- getFromNamespace(".oob_pst", "OmicsBag")(
    weighted_selection_rate = c(0, 1),
    bootstrap_replicates = 11,
    total_features = 2
  )
  testthat::expect_identical(out$equivalent_count, c(0L, 11L))
})

testthat::test_that("internal PST validates total_features", {
  testthat::expect_error(
    OmicsBag:::.omicsbag_pst_estimation(data.frame(Frequency = c(2L, 1L)), bootN = 10),
    "total_features"
  )
})

testthat::test_that("PST pi uses only features selected at least once", {
  out <- OmicsBag:::.omicsbag_pst_estimation(
    data.frame(Frequency = c(4L, 2L, 0L, 0L)),
    bootN = 10,
    total_features = 100
  )
  testthat::expect_equal(out$pi, (4 + 2) / (10 * 2))
  testthat::expect_equal(out$pvalue[3:4], c(1, 1))
})

testthat::test_that("PST selection uses adjusted PST values", {
  x <- data.frame(
    feature = c("A", "B", "C"),
    frequency = c(10L, 8L, 1L),
    score = c(10, 8, 1),
    pst_p_adjust = c(0.01, 0.04, 0.5)
  )
  testthat::expect_identical(
    omicsbag_selected_features(x, method = "PST"),
    c("A", "B")
  )
})

testthat::test_that("PST probabilities stay in the closed unit interval", {
  out <- OmicsBag:::.oob_pst(c(0, 1, 0.5), bootstrap_replicates = 10,
                             total_features = 3)
  testthat::expect_true(all(is.finite(out$pvalue)))
  testthat::expect_true(all(out$pvalue >= 0 & out$pvalue <= 1))
})
