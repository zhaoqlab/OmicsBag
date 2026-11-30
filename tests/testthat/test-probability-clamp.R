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
