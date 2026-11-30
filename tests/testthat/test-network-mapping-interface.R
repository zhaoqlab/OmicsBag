testthat::test_that("composite protein identifiers normalize to UniProt", {
  x <- OmicsBag::normalize_feature_mapping(
    feature_names = c("PROTEIN::MAP3K4|Q9Y6R4", "sp|P04637|P53_HUMAN", "TP53"),
    omics_type = "PROTEIN"
  )
  testthat::expect_equal(x$target_id[1:2], c("Q9Y6R4", "P04637"))
  testthat::expect_equal(x$target_id_type[1:2], c("uniprot", "uniprot"))
  testthat::expect_equal(x$target_id[3], "TP53")
  testthat::expect_equal(x$target_id_type[3], "symbol")
  testthat::expect_equal(x$candidate_symbol[1:2], c("MAP3K4", NA_character_))
  testthat::expect_true(all(c("candidate_uniprot", "candidate_symbol",
                              "selected_id", "selection_reason",
                              "mapping_status") %in% names(x)))
})

testthat::test_that("protein preference is configurable", {
  x <- OmicsBag::normalize_feature_mapping(
    feature_names = "MAP3K4|Q9Y6R4", omics_type = "PROTEIN",
    protein_id_preference = "symbol"
  )
  testthat::expect_equal(x$target_id, "MAP3K4")
  testthat::expect_equal(x$target_id_type, "symbol")
})

testthat::test_that("annotation-aware protein fallback selects a resolvable symbol", {
  testthat::skip_if_not_installed("OmicsBagNetworkData")
  x <- OmicsBag::normalize_feature_mapping(
    feature_names = "TP53|Q00000", omics_type = "PROTEIN"
  )
  testthat::expect_equal(x$target_id, "TP53")
  testthat::expect_equal(x$target_id_type, "symbol")
  testthat::expect_equal(x$mapping_status, "mapped")
  testthat::expect_match(x$selection_reason, "fallback_symbol")
})

testthat::test_that("normalization output is accepted by the resolver", {
  x <- OmicsBag::normalize_feature_mapping(
    feature_names = c("A", "B"), omics_type = "PROTEIN"
  )
  testthat::expect_equal(names(x)[1:4],
                         c("feature_id", "omics_type", "target_id", "target_id_type"))
  resolved <- OmicsBag::resolve_feature_mapping(
    feature_names = c("A", "B"), omics_type = "PROTEIN",
    feature_mapping = x, warn_unmapped = FALSE
  )
  testthat::expect_equal(resolved$feature_id, c("A", "B"))
})

testthat::test_that("network_preflight returns source-level diagnostics", {
  testthat::skip_if_not_installed("OmicsBagNetworkData")
  report <- OmicsBag::network_preflight(
    feature_names = c("TP53", "EGFR"),
    omics_type = "RNA",
    network_mode = "auto"
  )
  testthat::expect_true(is.list(report))
  testthat::expect_true(all(c("source_summary", "block_summary",
                              "feature_mapping_summary", "weights") %in%
                             names(report)))
  testthat::expect_true(all(c("STRING", "Reactome") %in%
                            report$source_summary$source))
})
