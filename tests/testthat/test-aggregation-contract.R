testthat::test_that("aggregation public API is frequency/oob/both only", {
  f <- formals(OmicsBag)
  testthat::expect_equal(eval(f$aggregation), c("frequency", "oob", "both"))
  testthat::expect_equal(eval(f$oob_weight_strategy), c("raw", "rank", "shrink"))
})
