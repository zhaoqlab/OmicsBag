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
