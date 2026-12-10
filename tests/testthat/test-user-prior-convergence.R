testthat::test_that("OmicsBag exposes feature and network prior controls", {
  f <- names(formals(OmicsBag))
  testthat::expect_true(all(c(
    "prior_features", "prior_feature_weight", "prior_weights",
    "network_prior"
  ) %in% f))
})

testthat::test_that("prior_features maps exact and integrated gene suffixes", {
  x <- .omicsbag_user_feature_prior(
    feature_names = c("RNA::TP53", "PROT::TP53", "RNA::KRAS", "METH::cg1"),
    prior_features = c("TP53", "RNA::KRAS"),
    prior_feature_weight = 1.25
  )
  testthat::expect_equal(unname(x$weights[c("RNA::TP53", "PROT::TP53", "RNA::KRAS")]),
                         c(1.25, 1.25, 1.25))
  testthat::expect_equal(unname(x$weights["METH::cg1"]), 1)
  testthat::expect_setequal(
    x$matched_features,
    c("RNA::TP53", "PROT::TP53", "RNA::KRAS")
  )
})

testthat::test_that("unsupported score-prior tuning helpers are not public", {
  testthat::expect_false(exists("prior_strength_grid", inherits = TRUE))
  testthat::expect_false(exists("select_glmnet_prior_strength", inherits = TRUE))
  testthat::expect_false(exists("select_learner_prior_strength", inherits = TRUE))
  testthat::expect_false(exists("permute_prior_weights", inherits = TRUE))
})
