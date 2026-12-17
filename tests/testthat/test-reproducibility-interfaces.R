load_expression_data_for_test <- function() {
  env <- new.env(parent = emptyenv())
  utils::data("ExpressionData", package = "OmicsBag", envir = env)
  SummarizedExperiment::SummarizedExperiment(
    assays = list(x = SummarizedExperiment::assay(env$ExpressionData)),
    colData = SummarizedExperiment::colData(env$ExpressionData)
  )
}

testthat::test_that("session and preflight interfaces report a valid basic analysis", {
  ExpressionData <- load_expression_data_for_test()
  rownames(ExpressionData) <- paste0("feature_", seq_len(nrow(ExpressionData)))
  colnames(ExpressionData) <- paste0("sample_", seq_len(ncol(ExpressionData)))

  report <- omicsbag_preflight(
    data = ExpressionData, outcome = "label", family = "binomial",
    bootstrap_replicates = 3L, foldid = rep(1:4, length.out = ncol(ExpressionData))
  )
  testthat::expect_true(report$ok)
  testthat::expect_length(report$errors, 0L)
  testthat::expect_true(all(c("R_version", "OmicsBag_version", "package_versions") %in%
                              names(report$session)))

  session <- omicsbag_session_info()
  testthat::expect_identical(session$OmicsBag_version,
                              as.character(utils::packageVersion("OmicsBag")))
  testthat::expect_true("glmnet" %in% names(session$package_versions))
})

testthat::test_that("preflight rejects malformed external resampling inputs", {
  ExpressionData <- load_expression_data_for_test()
  rownames(ExpressionData) <- paste0("feature_", seq_len(nrow(ExpressionData)))
  colnames(ExpressionData) <- paste0("sample_", seq_len(ncol(ExpressionData)))

  report <- omicsbag_preflight(
    data = ExpressionData, outcome = "label", family = "binomial",
    bootstrap_replicates = 2L, foldid = rep(1:2, length.out = ncol(ExpressionData))
  )
  testthat::expect_false(report$ok)
  testthat::expect_match(paste(report$errors, collapse = " "), "at least three folds")
})

testthat::test_that("preflight reports invalid assay, identifiers, and bootstrap indices together", {
  ExpressionData <- load_expression_data_for_test()
  broken <- ExpressionData
  SummarizedExperiment::assay(broken)[1L, 1L] <- NA_real_
  rownames(broken)[2L] <- rownames(broken)[1L]
  colnames(broken)[2L] <- colnames(broken)[1L]

  report <- omicsbag_preflight(
    data = broken, outcome = "missing_outcome", family = "binomial",
    bootstrap_replicates = 2L,
    bootstrap_indices = list(rep(0L, ncol(broken)))
  )
  errors <- paste(report$errors, collapse = " ")
  testthat::expect_false(report$ok)
  testthat::expect_match(errors, "finite numeric")
  testthat::expect_match(errors, "Feature names")
  testthat::expect_match(errors, "Sample names")
  testthat::expect_match(errors, "outcome")
  testthat::expect_match(errors, "bootstrap_indices")
})

testthat::test_that("external bootstrap indices and fold labels are retained and fingerprinted", {
  ExpressionData <- load_expression_data_for_test()
  rownames(ExpressionData) <- paste0("feature_", seq_len(nrow(ExpressionData)))
  colnames(ExpressionData) <- paste0("sample_", seq_len(ncol(ExpressionData)))
  sample_count <- ncol(ExpressionData)
  indices <- rep(list(seq_len(sample_count)), 3L)
  folds <- rep(1:4, length.out = sample_count)

  fit <- NULL
  testthat::expect_warning(
    fit <- OmicsBag(
      data = ExpressionData, outcome = "label", family = "binomial",
      bootstrap_replicates = 3L, bootstrap_indices = indices, foldid = folds,
      selection_method = "PST", plot = "none", seed = 1
    ),
    "exploratory selection thresholds"
  )
  testthat::expect_s3_class(fit, "omicsbag_fit")
  testthat::expect_true(fit$settings$bootstrap_indices_supplied)
  testthat::expect_true(fit$settings$foldid_supplied)
  testthat::expect_match(fit$settings$bootstrap_hash, "^[0-9a-f]{32}$")
  testthat::expect_match(fit$settings$foldid_hash, "^[0-9a-f]{32}$")
  testthat::expect_identical(
    fit$settings$foldid_policy,
    "user_supplied_sample_labels_mapped_to_bootstrap_bags"
  )
  testthat::expect_identical(fit$settings$pst_definition,
                              "active_features_shared_binomial_v1")
})

testthat::test_that("omicsbag_fit has a concise interactive print method", {
  fit <- structure(
    list(
      results = data.frame(feature = "A"),
      selection = list(effective_method = "CEP", panel_size = 1L),
      settings = list(family = "binomial", aggregation = "frequency",
                      bootstrap_replicates = 10L, valid_fit_count = 10L)
    ),
    class = c("omicsbag_fit", "list")
  )
  printed <- capture.output(print(fit))
  testthat::expect_match(paste(printed, collapse = "\n"), "<omicsbag_fit>")
  testthat::expect_match(paste(printed, collapse = "\n"), "selected features: 1")
})

testthat::test_that("OmicsBag rejects duplicated input sample IDs before fitting", {
  se <- load_expression_data_for_test()
  colnames(se) <- rep("duplicate", ncol(se))
  testthat::expect_error(
    OmicsBag(se, outcome = "label", family = "binomial"),
    "Sample IDs must be unique"
  )
})

testthat::test_that("Cox preflight uses the event label supplied to the fit", {
  se <- load_expression_data_for_test()
  n <- ncol(se)
  rownames(se) <- paste0("f", seq_len(nrow(se)))
  colnames(se) <- paste0("s", seq_len(n))
  SummarizedExperiment::colData(se)$time <- seq_len(n)
  for (event in list("died", 2L, 1L)) {
    censored <- if (is.character(event)) "alive" else event - 1L
    status <- rep(c(event, censored), length.out = n)
    if (is.character(event)) status <- factor(status)
    SummarizedExperiment::colData(se)$status <- status
    check <- omicsbag_preflight(se, c("time", "status"), family = "cox", cox_event = event)
    testthat::expect_true(check$ok)
  }
  check <- omicsbag_preflight(se, c("time", "status"), family = "cox", cox_event = "missing")
  testthat::expect_match(paste(check$errors, collapse = " "), "is not present")
})

testthat::test_that("session metadata records optional packages without loading them", {
  loaded_before <- "ggplot2" %in% loadedNamespaces()
  versions <- omicsbag_session_info()$package_versions
  testthat::expect_identical("ggplot2" %in% loadedNamespaces(), loaded_before)
  version <- tryCatch(as.character(utils::packageVersion("ggplot2")),
                      error = function(e) NA_character_)
  testthat::expect_identical(unname(versions["ggplot2"]), version)
})

testthat::test_that("bootstrap progress is on by default and can be silenced", {
  se <- load_expression_data_for_test()
  args <- list(data = se, outcome = "label", family = "binomial",
               selection_method = "PST", bootstrap_replicates = 3L, seed = 42L)
  shown <- utils::capture.output(
    visible_fit <- suppressWarnings(do.call(OmicsBag, args)), type = "message"
  )
  quiet <- utils::capture.output(
    quiet_fit <- suppressWarnings(do.call(OmicsBag, c(args, list(verbose = FALSE)))),
    type = "message"
  )
  testthat::expect_true(any(grepl("Bootstrap .*100% \\(3/3\\)", shown)))
  testthat::expect_length(quiet, 0L)
  testthat::expect_identical(visible_fit$results, quiet_fit$results)
})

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
  fit <- withCallingHandlers(wrapper(se), warning = function(w) {
    if (grepl("^No CEP elbow point was detected", conditionMessage(w))) {
      invokeRestart("muffleWarning")
    }
  })
  testthat::expect_s3_class(fit, "omicsbag_fit")
})


testthat::test_that("Cox fit settings distinguish requested and effective tie handling", {
  set.seed(1007)
  n <- 36L
  x <- matrix(rnorm(4L * n), 4L, n,
              dimnames = list(paste0("f", 1:4), paste0("s", seq_len(n))))
  status <- rep(c(1L, 0L), length.out = n)
  time <- rep(seq_len(n / 4L), each = 4L)
  se <- SummarizedExperiment::SummarizedExperiment(
    assays = list(x = x), colData = data.frame(time = time, status = status)
  )
  for (ties in c("efron", "breslow")) {
    fit <- suppressWarnings(OmicsBag(
      se, c("time", "status"), family = "cox",
      learner = omicsbag_glmnet(cox_ties = ties),
      bootstrap_replicates = 2L, bootstrap_indices = rep(list(seq_len(n)), 2L),
      foldid = rep(1:3, length.out = n), selection_method = "PST",
      plot = "none", seed = 1007, verbose = FALSE
    ))
    expected <- if ("cox.ties" %in% names(formals(glmnet::glmnet))) ties else "breslow"
    testthat::expect_identical(fit$settings$glmnet_cox_ties_requested, ties)
    testthat::expect_identical(fit$settings$glmnet_cox_ties_effective, expected)
    testthat::expect_gt(fit$settings$valid_fit_count, 0L)
  }
})

testthat::test_that("preflight validates outcome encoding and resampling settings", {
  se <- load_expression_data_for_test()
  n <- ncol(se)
  rownames(se) <- paste0("f", seq_len(nrow(se)))
  colnames(se) <- paste0("s", seq_len(n))
  SummarizedExperiment::colData(se)$response <- rep(c("R", "NR"), length.out = n)
  SummarizedExperiment::colData(se)$count <- rep(-1, n)
  SummarizedExperiment::colData(se)$continuous <- rep(NA_real_, n)
  testthat::expect_false(omicsbag_preflight(se, "response", "binomial")$ok)
  testthat::expect_true(omicsbag_preflight(se, "response", "binomial", positive_class = "R")$ok)
  testthat::expect_false(omicsbag_preflight(se, "response", "binomial", positive_class = "missing")$ok)
  testthat::expect_false(omicsbag_preflight(se, "count", "poisson")$ok)
  testthat::expect_false(omicsbag_preflight(se, "continuous", "gaussian")$ok)
  testthat::expect_false(omicsbag_preflight(se, "response", "multinomial")$ok)
  testthat::expect_false(omicsbag_preflight(se, "count", "mgaussian")$ok)
  indices <- list(seq_len(round(n / 2)))
  checked <- omicsbag_preflight(se, "response", "binomial", positive_class = "R",
    bootstrap_replicates = 1L, bootstrap_indices = indices,
    bootstrap_sample_ratio = 0.5, bootstrap_replace = FALSE,
    foldid = rep(1:5, length.out = n), nfolds = 4L)
  testthat::expect_true(checked$ok)
  testthat::expect_match(paste(checked$warnings, collapse = " "), "defines 5 folds")
  testthat::expect_false(omicsbag_preflight(se, "response", "binomial", positive_class = "R",
    bootstrap_replicates = 1L, bootstrap_indices = indices)$ok)
  testthat::expect_false(omicsbag_preflight(se, "response", "binomial", positive_class = "R",
    bootstrap_replicates = 1L, bootstrap_indices = list(rep(1L, round(n / 2))),
    bootstrap_sample_ratio = 0.5, bootstrap_replace = FALSE)$ok)
})
