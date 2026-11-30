testthat::test_that("binomial learner prediction absorbs numerical spillover", {
  out <- OmicsBag:::.clamp_probability(
    c(-8 * .Machine$double.eps, 1 + 8 * .Machine$double.eps),
    name = "Binomial learner predictions"
  )
  testthat::expect_equal(out, c(0, 1))
})
