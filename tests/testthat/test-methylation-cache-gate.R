small_string_fixture <- function() {
  testthat::test_path("fixtures", "network", "STRING")
}

small_methylation_mapping <- function() {
  data.frame(
    feature_id = c("cg00000029", "cg00000108", "cg00000109"),
    omics_type = "METH",
    target_id = c("TP53", "TP53", "TP53"),
    target_id_type = "symbol",
    stringsAsFactors = FALSE
  )
}

testthat::test_that("METH coverage gate uses model-feature denominator", {
  mapping <- data.frame(
    feature_id = c("cg_supported", "cg_unresolved"),
    omics_type = "METH",
    target_id = c("TP53", "NOT_IN_FIXTURE"),
    target_id_type = "symbol",
    stringsAsFactors = FALSE
  )
  fit <- OmicsBag:::build_omics_network_prior(
    feature_names = mapping$feature_id,
    omics_type = "METH",
    network_mode = "auto",
    annotation_bundle = testthat::test_path("fixtures", "network", "annotation"),
    network_snapshots = c(STRING = small_string_fixture()),
    feature_mapping = mapping,
    network_min_coverage = 0,
    return_report = TRUE
  )
  key <- grep("STRING$", names(fit$source_reports), value = TRUE)[1]
  testthat::expect_equal(
    fit$source_reports[[key]]$feature_level_coverage, 0.5, tolerance = 1e-12
  )
  testthat::expect_equal(fit$source_reports[[key]]$features, 2L)
  testthat::expect_equal(fit$source_reports[[key]]$mapped, 1L)
})

testthat::test_that("METH source options bypass precomputed cache", {
  fit <- OmicsBag:::build_omics_network_prior(
    feature_names = small_methylation_mapping()$feature_id,
    omics_type = "METH",
    network_mode = "auto",
    annotation_bundle = testthat::test_path("fixtures", "network", "annotation"),
    network_snapshots = c(STRING = small_string_fixture()),
    network_options = list(STRING = list(score_threshold = 900)),
    feature_mapping = small_methylation_mapping(),
    return_report = TRUE
  )
  key <- grep("STRING$", names(fit$source_reports), value = TRUE)[1]
  testthat::expect_identical(
    isTRUE(fit$source_reports[[key]]$precomputed_source_score), FALSE
  )
})

testthat::test_that("METH explicit snapshots bypass precomputed cache", {
  fit <- OmicsBag:::build_omics_network_prior(
    feature_names = small_methylation_mapping()$feature_id,
    omics_type = "METH",
    network_mode = "auto",
    annotation_bundle = testthat::test_path("fixtures", "network", "annotation"),
    network_snapshots = c(STRING = small_string_fixture()),
    feature_mapping = small_methylation_mapping(),
    return_report = TRUE
  )
  key <- grep("STRING$", names(fit$source_reports), value = TRUE)[1]
  testthat::expect_identical(
    isTRUE(fit$source_reports[[key]]$precomputed_source_score), FALSE
  )
})
