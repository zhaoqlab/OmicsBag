testthat::test_that("group fold assignment handles singleton candidates safely", {
  groups <- rep(paste0("g", seq_len(5L)), c(4L, 3L, 2L, 1L, 1L))
  set.seed(1004)
  foldid <- OmicsBag:::.make_omicsbag_foldid(
    y = seq_along(groups), family = "gaussian", nfolds = 3L,
    seed = NULL, groups = groups
  )
  group_folds <- tapply(foldid, groups, function(x) length(unique(x)))
  testthat::expect_true(all(group_folds == 1L))
  testthat::expect_true(all(foldid %in% 1:3))
  fold_sizes <- as.numeric(table(foldid))
  testthat::expect_equal(sort(fold_sizes), c(3, 4, 4))
  testthat::expect_lte(max(fold_sizes) - min(fold_sizes), 1)
})

testthat::test_that("supplied foldid cannot split a cv_group", {
  testthat::expect_error(
    OmicsBag:::.validate_omicsbag_group_foldid(
      cv_group = c("A", "A", "B", "B", "C", "C"),
      foldid = c(1L, 2L, 2L, 2L, 3L, 3L)
    ),
    "cv_group.*one fold"
  )
  testthat::expect_invisible(
    OmicsBag:::.validate_omicsbag_group_foldid(
      cv_group = c("A", "A", "B", "B", "C", "C"),
      foldid = c(1L, 1L, 2L, 2L, 3L, 3L)
    )
  )
})
