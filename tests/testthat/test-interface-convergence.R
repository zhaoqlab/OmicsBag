testthat::test_that("zero penalty capability is enforced for adapter priors", {
  learner <- OmicsBag::omicsbag_glmnet()
  learner_data <- unclass(learner)
  learner_data$capabilities$unpenalized_covariates <- FALSE
  learner_data$apply_feature_prior <- function(
      prior_weights, strength, feature_names, control) {
    list(
      penalty_factor = c(0, rep(1, length(feature_names) - 1L)),
      control = control
    )
  }
  learner <- structure(learner_data, class = class(learner))
  testthat::expect_error(
    OmicsBag::omicsbag_learner_apply_feature_prior(
      learner = learner,
      prior_weights = c(a = 1, b = 1),
      feature_names = c("a", "b")
    ),
    "Zero penalty factors returned by apply_feature_prior"
  )
})

testthat::test_that("snapshot discovery is strict and file-only", {
  find_snapshot <- getFromNamespace(".find_snapshot_file", "OmicsBag")
  resolve_snapshot <- getFromNamespace(".resolve_snapshot_file", "OmicsBag")
  snapshot_dir <- tempfile("omicsbag_snapshot_")
  dir.create(snapshot_dir)
  testthat::expect_error(
    find_snapshot(snapshot_dir, "^links[.]tsv$", "links"),
    "Could not find"
  )
  one <- file.path(snapshot_dir, "links.tsv")
  writeLines("source\\ttarget", one)
  testthat::expect_identical(
    resolve_snapshot(snapshot_dir, NULL, "^links[.]tsv$", "links"),
    normalizePath(one, winslash = "/", mustWork = TRUE)
  )
  dir.create(file.path(snapshot_dir, "links.tsv.directory"))
  file.copy(one, file.path(snapshot_dir, "links-copy.tsv"))
  testthat::expect_error(
    find_snapshot(snapshot_dir, "^links.*[.]tsv$", "links"),
    "Multiple links files"
  )
  testthat::expect_error(
    resolve_snapshot(snapshot_dir, "links.tsv.directory", "^links[.]tsv$", "links"),
    "must refer to a file"
  )
})
