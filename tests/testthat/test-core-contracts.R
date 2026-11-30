testthat::test_that("binomial positive-class contract is strict", {
  prep <- .prepare_omicsbag_outcome
  y <- matrix(c("case", "control", "case", "control"), ncol = 1)
  testthat::expect_error(
    prep(y, family = "binomial", positive_class = NULL),
    "positive_class"
  )
})

testthat::test_that("filter returns valid column indices that map back to feature names", {
  set.seed(1)
  x <- matrix(rnorm(80), nrow = 20, ncol = 4,
              dimnames = list(NULL, c("A", "B", "C", "D")))
  y <- matrix(seq_len(20) + rnorm(20, sd = 0.1), ncol = 1)
  x[, "A"] <- as.numeric(y) + rnorm(20, sd = 0.05)
  idx <- .omicsbag_filter(
    fmat = x, fout.mat = y, filter_method = "spearman",
    family = "gaussian", filter_threshold_method = "rank",
    filter_rank_fraction = 0.5, filter_min_features = 1,
    filter_max_features = 2
  )
  testthat::expect_true(is.numeric(idx))
  testthat::expect_true(all(idx >= 1 & idx <= ncol(x)))
  testthat::expect_false(anyDuplicated(idx) > 0)
  testthat::expect_true(all(colnames(x)[idx] %in% colnames(x)))
})

testthat::test_that("OOB weight transform returns zero rather than frequency fallback", {
  w <- .omicsbag_transform_oob_weights(
    c(0, 0, 0), strategy = "shrink", valid = c(TRUE, TRUE, TRUE)
  )
  testthat::expect_equal(w, c(0, 0, 0))
  testthat::expect_null(attr(w, "oob_weight_fallback_type"))
})
