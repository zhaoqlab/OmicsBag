testthat::test_that("size_prior block and feature weights are deterministic", {
  groups <- c(A = "RNA", B = "RNA", C = "RNA", D = "RNA", E = "METH")
  got <- .omicsbag_size_prior_feature_weights(
    names(groups), groups, size_gamma = 0.25
  )
  testthat::expect_equal(as.numeric(got$group_sizes), c(1, 4))
  testthat::expect_equal(unname(got$block_weights), c(13 / 12, 11 / 12), tolerance = 1e-12)
  testthat::expect_equal(unname(got$feature_weights), c(rep(11 / 12, 4), 13 / 12), tolerance = 1e-12)
  testthat::expect_equal(mean(got$block_weights), 1, tolerance = 1e-12)
})

testthat::test_that("custom size_prior validates and preserves relative weights", {
  groups <- c(A = "RNA", B = "RNA", C = "METH")
  got <- .omicsbag_custom_omics_feature_weights(
    names(groups), groups, c(RNA = 2, METH = 1)
  )
  testthat::expect_equal(unname(got$block_weights), c(4 / 3, 2 / 3), tolerance = 1e-12)
  testthat::expect_equal(unname(got$feature_weights), c(4 / 3, 4 / 3, 2 / 3), tolerance = 1e-12)
  testthat::expect_error(
    .omicsbag_custom_omics_feature_weights(names(groups), groups, c(RNA = 1)),
    "missing weights"
  )
})

testthat::test_that("CEP with no elbow is a safe empty selection", {
  x <- data.frame(
    feature = paste0("f", 1:3), frequency = c(3, 2, 1), score = c(3, 2, 1),
    elbow_point = c("", "", ""), stringsAsFactors = FALSE
  )
  got <- .omicsbag_cep_selection(x, "middle")
  testthat::expect_length(got$elbow_positions, 0L)
  testthat::expect_true(is.na(got$chosen_position))
  testthat::expect_identical(got$selected_features, character())
  testthat::expect_identical(
    omicsbag_selected_features(x, method = "CEP", elbow_point = "middle"), character()
  )
})

testthat::test_that("CEP panel boundary can legitimately yield one feature", {
  x <- data.frame(
    feature = paste0("f", 1:3), frequency = c(3, 2, 1), score = c(3, 2, 1),
    elbow_point = c("", "*", ""), stringsAsFactors = FALSE
  )
  got <- .omicsbag_cep_selection(x, "first")
  testthat::expect_identical(got$selected_features, "f1")
  testthat::expect_length(
    omicsbag_selected_features(x, method = "CEP", elbow_point = "first"), 1L
  )
})
