testthat::test_that("OmicsBag resolves data symbols from a caller wrapper", {
  testthat::skip_if_not_installed("SummarizedExperiment")
  set.seed(1001)
  se <- SummarizedExperiment::SummarizedExperiment(
    assays = list(x = matrix(rnorm(80), nrow = 4)),
    colData = data.frame(y = rep(c(0, 1), each = 10))
  )
  wrapper <- function(x) {
    OmicsBag(data = x, outcome = "y", bootstrap_replicates = 5,
             selection_method = "CEP", plot = "none")
  }
  fit <- wrapper(se)
  testthat::expect_s3_class(fit, "omicsbag_fit")
})
