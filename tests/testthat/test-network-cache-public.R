testthat::test_that("public auto cache retains Protein sources", {
  testthat::skip_if_not_installed("OmicsBagNetworkData")
  testthat::skip_if_not(
    identical(as.character(utils::packageVersion("OmicsBagNetworkData")), "1.0.0"),
    "Requires the public OmicsBagNetworkData 1.0.0 resource contract."
  )
  features <- c("TP53", "EGFR", "AKT1", "MAPK1")
  report <- OmicsBag:::build_omics_network_prior(
    feature_names = features,
    omics_type = "PROTEIN",
    network_mode = "auto",
    strength = 0.25,
    lower = 0.75,
    upper = 4 / 3,
    return_report = TRUE
  )
  source_rows <- report$source_summary
  retained <- source_rows$source[source_rows$status == "retained"]
  testthat::expect_true(all(c("STRING", "SIGNOR", "Reactome") %in% retained))
  testthat::expect_equal(
    source_rows$coverage[match(c("STRING", "SIGNOR", "Reactome"), source_rows$source)],
    c(1, 1, 1)
  )
})

testthat::test_that("public auto cache retains sources for RNA and Protein blocks", {
  testthat::skip_if_not_installed("OmicsBagNetworkData")
  testthat::skip_if_not(
    identical(as.character(utils::packageVersion("OmicsBagNetworkData")), "1.0.0"),
    "Requires the public OmicsBagNetworkData 1.0.0 resource contract."
  )
  features <- c("RNA::TP53", "RNA::MYC", "PROTEIN::TP53", "PROTEIN::EGFR")
  groups <- stats::setNames(c("RNA", "RNA", "PROTEIN", "PROTEIN"), features)
  report <- OmicsBag:::build_omics_network_prior(
    feature_names = features,
    omics_groups = groups,
    omics_type = c(RNA = "RNA", PROTEIN = "PROTEIN"),
    network_mode = "auto",
    strength = 0.25,
    lower = 0.75,
    upper = 4 / 3,
    return_report = TRUE
  )
  protein <- report$source_summary[report$source_summary$block == "PROTEIN", , drop = FALSE]
  testthat::expect_true(all(c("STRING", "SIGNOR", "Reactome") %in%
                              protein$source[protein$status == "retained"]))
})
