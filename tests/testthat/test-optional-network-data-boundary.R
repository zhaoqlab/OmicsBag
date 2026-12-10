testthat::test_that("network data is not required for the no-network path", {
  defaults <- eval(formals(OmicsBag::OmicsBag)$network_prior)
  testthat::expect_identical(defaults[[1L]], "none")
})

testthat::test_that("automatic annotation reports the optional dependency", {
  if (requireNamespace("OmicsBagNetworkData", quietly = TRUE)) testthat::skip("data package installed")
  testthat::expect_error(
    OmicsBag:::load_annotation_bundle(),
    "Automatic network annotation requires the optional package"
  )
})

testthat::test_that("explicit feature mappings can support custom sources without data package", {
  if (requireNamespace("OmicsBagNetworkData", quietly = TRUE)) testthat::skip("data package installed")
  mapping <- data.frame(feature_id = "TP53", omics_type = "RNA",
                        target_id = "TP53", target_id_type = "raw",
                        stringsAsFactors = FALSE)
  out <- OmicsBag:::resolve_feature_mapping("TP53", omics_type = "RNA",
                                             feature_mapping = mapping,
                                             warn_unmapped = FALSE)
  testthat::expect_identical(out$mapping_status, "raw_custom_id")
})

testthat::test_that("core resource inspector has a stable no-data boundary", {
  if (requireNamespace("OmicsBagNetworkData", quietly = TRUE)) {
    testthat::skip("Optional data package installed in this test library")
  }
  resources <- omicsbag_network_resources()
  testthat::expect_true(all(c("source", "bundled", "usable", "reason", "path") %in%
                              names(resources)))
  testthat::expect_setequal(
    resources$source,
    c("STRING", "KEGG", "Reactome", "Hetionet", "SIGNOR", "TargetScan")
  )
  testthat::expect_false(any(resources$bundled))
  testthat::expect_false(any(resources$usable))
})
