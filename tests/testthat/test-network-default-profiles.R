testthat::test_that("Hetionet compatibility is explicit and disease-specific", {
  testthat::expect_true(.omicsbag_hetionet_compatible_type("RNA"))
  testthat::expect_true(.omicsbag_hetionet_compatible_type("PROTEIN"))
  testthat::expect_true(.omicsbag_hetionet_compatible_type("CNV"))
  testthat::expect_true(.omicsbag_hetionet_compatible_type("MUTATION"))
  testthat::expect_false(.omicsbag_hetionet_compatible_type("MIRNA"))
  testthat::expect_false(.omicsbag_hetionet_compatible_type("METABOLOMICS"))
})

testthat::test_that("default profiles contain the expected sources", {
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
      feature_names = "hsa-let-7a-5p", omics_type = "MIRNA",
      network_mode = "auto", network_snapshots = list(),
      annotation_bundle = testthat::test_path("fixtures", "network", "annotation")
    ),
    "does not bundle TargetScan"
  )
})

testthat::test_that("model and network builder expose their network mode controls", {
  f <- names(formals(OmicsBag))
  testthat::expect_true("network_prior" %in% f)

  bf <- names(formals(OmicsBag:::build_omics_network_prior))
  testthat::expect_true("network_mode" %in% bf)
})

testthat::test_that("auto mode rejects manual network configuration", {
  testthat::expect_error(
    OmicsBag:::build_omics_network_prior(
      feature_names = "TP53",
      omics_type = "RNA",
      network_mode = "auto",
      network_sources = "STRING"
    ),
    "fixed default network profiles"
  )
  testthat::expect_error(
    OmicsBag:::build_omics_network_prior(
      feature_names = "TP53",
      omics_type = "RNA",
      network_mode = "auto",
      network_source_weights = c(STRING = 1)
    ),
    "fixed default network profiles"
  )
})

testthat::test_that("manual mode requires explicit sources and weights", {
  testthat::expect_error(
    OmicsBag:::build_omics_network_prior(
      feature_names = "TP53", omics_type = "RNA", network_mode = "manual"
    ),
    "requires network_sources"
  )
  testthat::expect_error(
    OmicsBag:::build_omics_network_prior(
      feature_names = "TP53", omics_type = "RNA", network_mode = "manual",
      network_sources = "STRING"
    ),
    "requires network_source_weights"
  )
})

testthat::test_that("manual source weights reject unused source names", {
  testthat::expect_error(
    .omicsbag_resolve_manual_source_weights(
      c(STRING = 1, KEGG = 1), "RNA", "RNA", "STRING"
    ),
    "unused source"
  )
})

testthat::test_that("manual Hetionet disease id must select Hetionet", {
  testthat::expect_error(
    OmicsBag:::build_omics_network_prior(
      feature_names = "TP53", omics_type = "RNA", network_mode = "manual",
      network_sources = "STRING", network_source_weights = c(STRING = 1),
      hetionet_disease_id = "Disease::example", network_snapshots = list(),
      annotation_bundle = testthat::test_path("fixtures", "network", "annotation")
    ),
    "Hetionet is not present"
  )
})

testthat::test_that("manual weights are strictly positive", {
  testthat::expect_error(
    .omicsbag_resolve_manual_source_weights(
      c(STRING = 1, KEGG = 0), "RNA", "RNA", c("STRING", "KEGG")
    ),
    "strictly positive"
  )
})

testthat::test_that("manual built-in source must have a readable snapshot", {
  testthat::expect_error(
    OmicsBag:::build_omics_network_prior(
      feature_names = "TP53", omics_type = "RNA", network_mode = "manual",
      network_sources = "STRING", network_source_weights = c(STRING = 1),
      network_snapshots = list(),
      annotation_bundle = testthat::test_path("fixtures", "network", "annotation")
    ),
    "no readable snapshot"
  )
})

testthat::test_that("named snapshots override bundled resources source by source", {
  tmp <- tempfile("omicsbag-kegg-")
  dir.create(tmp)
  old_builtin <- OmicsBag:::.omicsbag_builtin_network_snapshots
  assignInNamespace(
    ".omicsbag_builtin_network_snapshots",
    function() list(STRING = "bundled-string", Reactome = "bundled-reactome"),
    ns = "OmicsBag"
  )
  on.exit(assignInNamespace(".omicsbag_builtin_network_snapshots", old_builtin,
                            ns = "OmicsBag"), add = TRUE)
  resolved <- OmicsBag:::.omicsbag_normalize_snapshot_dirs(list(KEGG = tmp))
  testthat::expect_identical(resolved$STRING, "bundled-string")
  testthat::expect_identical(resolved$Reactome, "bundled-reactome")
  testthat::expect_identical(resolved$KEGG, tmp)
})


testthat::test_that("auto source weighting is fixed to evidence-class equal", {
  w <- .omicsbag_compute_source_weights(
    c("STRING", "Reactome"),
    c("interaction", "pathway"),
    network_mode = "auto", network_source_weights = NULL,
    block = "RNA", omics_type = "RNA"
  )
  testthat::expect_equal(unname(w), c(0.5, 0.5))
})

testthat::test_that("manual mode supports packaged plus local sources with explicit proportions", {
  w <- .omicsbag_compute_source_weights(
    c("STRING", "Reactome", "KEGG"),
    c("interaction", "pathway", "pathway"),
    network_mode = "manual",
    network_source_weights = c(STRING = 1/2, Reactome = 1/4, KEGG = 1/4),
    block = "RNA", omics_type = "RNA"
  )
  testthat::expect_equal(unname(w), c(0.5, 0.25, 0.25))
  testthat::expect_named(w, c("STRING", "Reactome", "KEGG"))
})
