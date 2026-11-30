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
