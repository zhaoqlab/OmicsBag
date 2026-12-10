testthat::test_that("OmicsBag exposes aggregation and inference controls", {
  f <- names(formals(OmicsBag))
  testthat::expect_true(all(c(
    "aggregation", "selection_method", "permutation",
    "permutation_replicates", "max_permutation_replicates",
    "keep_permutation_scores"
  ) %in% f))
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
