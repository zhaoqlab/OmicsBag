testthat::test_that("model and network builder expose their network mode controls", {
  f <- names(formals(OmicsBag))
  testthat::expect_true("network_prior" %in% f)
  testthat::expect_false("network_weighting" %in% f)

  bf <- names(formals(OmicsBag:::build_omics_network_prior))
  testthat::expect_true("network_mode" %in% bf)
  testthat::expect_false("network_weighting" %in% bf)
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
      annotation_bundle = testthat::test_path("fixtures", "network", "annotation"),
      hetionet_disease_id = "Disease::example"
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
      annotation_bundle = testthat::test_path("fixtures", "network", "annotation"),
      network_snapshots = list()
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
