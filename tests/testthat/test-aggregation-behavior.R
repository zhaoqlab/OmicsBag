testthat::test_that("aggregation API exposes frequency/oob/both and raw OOB default", {
  f <- formals(OmicsBag)
  testthat::expect_equal(eval(f$aggregation), c("frequency", "oob", "both"))
  testthat::expect_equal(eval(f$oob_weight_strategy), c("raw", "rank", "shrink"))
})

testthat::test_that("built-in glmnet learner legalizes one feature", {
  learner <- omicsbag_glmnet()
  testthat::expect_equal(learner$capabilities$min_features, 1L)
  testthat::expect_identical(learner$control$lambda_type, "lambda.min")
})

testthat::test_that("single-feature binomial fit uses explicit logistic fallback", {
  testthat::skip_if_not_installed("glmnet")
  set.seed(9014)
  x <- matrix(rnorm(80), ncol = 1L, dimnames = list(NULL, "x1"))
  y <- as.integer(x[, 1L] + rnorm(nrow(x), sd = 0.5) > 0)
  fit <- omicsbag_learner_fit(
    learner = omicsbag_glmnet(), x = x, y = y,
    family = "binomial", nfolds = 4L, seed = 9014L
  )
  testthat::expect_s3_class(fit$model, "omicsbag_single_binomial_glm")
  pred <- omicsbag_learner_predict(fit, x)
  testthat::expect_length(pred, nrow(x))
  testthat::expect_true(all(is.finite(pred)))
})

testthat::test_that("gaussian and poisson learner paths fit and predict", {
  testthat::skip_if_not_installed("glmnet")
  set.seed(9016)
  x <- matrix(rnorm(120), nrow = 30L, ncol = 4L,
              dimnames = list(NULL, paste0("x", 1:4)))

  gaussian_fit <- omicsbag_learner_fit(
    learner = omicsbag_glmnet(), x = x,
    y = as.numeric(x[, 1L] + rnorm(30L, sd = 0.2)),
    family = "gaussian", nfolds = 3L, seed = 9016L
  )
  gaussian_pred <- omicsbag_learner_predict(gaussian_fit, x)
  testthat::expect_length(gaussian_pred, nrow(x))
  testthat::expect_true(all(is.finite(gaussian_pred)))

  poisson_fit <- omicsbag_learner_fit(
    learner = omicsbag_glmnet(), x = x,
    y = rpois(30L, lambda = exp(pmin(1, 0.5 + x[, 1L]))),
    family = "poisson", nfolds = 3L, seed = 9016L
  )
  poisson_pred <- omicsbag_learner_predict(poisson_fit, x)
  testthat::expect_length(poisson_pred, nrow(x))
  testthat::expect_true(all(is.finite(poisson_pred)))
})
