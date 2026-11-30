testthat::test_that("explicit numeric sample IDs align Cox covariates by name", {
  covariates <- data.frame(
    age = c(10, 20, 30),
    row.names = c("1", "2", "3")
  )
  got <- .prepare_omicsbag_covariates(
    covariates, sample_names = c("3", "1", "2"), n = 3L
  )
  testthat::expect_equal(
    unname(got[, ".cov_age"]), c(30, 10, 20)
  )
  testthat::expect_identical(rownames(got), c("3", "1", "2"))
})

testthat::test_that("automatically generated covariate rows remain positional", {
  covariates <- data.frame(age = c(10, 20, 30))
  got <- .prepare_omicsbag_covariates(
    covariates, sample_names = c("3", "1", "2"), n = 3L
  )
  testthat::expect_equal(unname(got[, ".cov_age"]), c(10, 20, 30))
  testthat::expect_identical(rownames(got), c("3", "1", "2"))
})

testthat::test_that("mismatched explicit covariate IDs fail with diagnostics", {
  covariates <- data.frame(
    age = c(10, 20, 30),
    row.names = c("1", "2", "4")
  )
  testthat::expect_error(
    .prepare_omicsbag_covariates(
      covariates, sample_names = c("1", "2", "3"), n = 3L
    ),
    "missing IDs: 3.*extra IDs: 4"
  )
})
