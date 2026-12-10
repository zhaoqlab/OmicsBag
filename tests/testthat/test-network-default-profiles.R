testthat::test_that("Hetionet compatibility is explicit and disease-specific", {
  testthat::expect_true(.omicsbag_hetionet_compatible_type("RNA"))
  testthat::expect_true(.omicsbag_hetionet_compatible_type("PROTEIN"))
  testthat::expect_true(.omicsbag_hetionet_compatible_type("CNV"))
  testthat::expect_true(.omicsbag_hetionet_compatible_type("MUTATION"))
  testthat::expect_false(.omicsbag_hetionet_compatible_type("MIRNA"))
  testthat::expect_false(.omicsbag_hetionet_compatible_type("METABOLOMICS"))
})

testthat::test_that("frozen profiles contain only the agreed source combinations", {
  testthat::expect_identical(omicsbag_network_defaults("RNA")$source,
                             c("STRING", "Reactome"))
  testthat::expect_identical(omicsbag_network_defaults("RPPA")$source,
                             c("STRING", "SIGNOR", "Reactome"))
  testthat::expect_identical(omicsbag_network_defaults("PHOS")$source,
                             c("SIGNOR", "STRING"))
  testthat::expect_identical(omicsbag_network_defaults("miRNA")$source,
                             character())
  testthat::expect_identical(omicsbag_network_defaults("METH")$source,
                             c("STRING", "Reactome"))
  testthat::expect_identical(omicsbag_network_defaults("CNV")$source,
                             c("STRING", "Reactome"))
  testthat::expect_identical(omicsbag_network_defaults("MUT")$source,
                             c("STRING", "Reactome"))
})

testthat::test_that("public miRNA auto mode explains the TargetScan boundary", {
  testthat::expect_error(
    OmicsBag:::build_omics_network_prior(
      annotation_bundle = testthat::test_path("fixtures", "network", "annotation"),
      feature_names = "hsa-let-7a-5p", omics_type = "MIRNA",
      network_mode = "auto"
    ),
    "does not bundle TargetScan"
  )
})
