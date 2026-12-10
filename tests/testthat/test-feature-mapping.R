testthat::test_that("model and network prior accept a common feature mapping", {
  f <- names(formals(OmicsBag))
  testthat::expect_true(all(c("feature_mapping", "annotation_bundle") %in% f))
  testthat::expect_false("network_feature_ids" %in% f)
  nf <- names(formals(OmicsBag:::build_omics_network_prior))
  testthat::expect_true(all(c("feature_mapping", "annotation_bundle") %in% nf))
  testthat::expect_false("network_feature_ids" %in% nf)
})

testthat::test_that("integrate_omics_data emits common feature mapping", {
  rna <- matrix(1:4, 2, 2, dimnames = list(c("P1", "P2"), c("TP53", "KRAS")))
  out <- integrate_omics_data(list(RNA = rna))
  testthat::expect_true(all(c("feature_id", "omics_type", "target_id", "target_id_type") %in%
                              names(out$feature_mapping)))
  testthat::expect_identical(out$feature_mapping$feature_id, c("RNA::TP53", "RNA::KRAS"))
  testthat::expect_identical(out$feature_mapping$target_id, c("TP53", "KRAS"))
  testthat::expect_true(all(out$feature_mapping$target_id_type == "auto"))
})

testthat::test_that("bundled annotation resolves common human IDs", {
  testthat::skip_if_not_installed("OmicsBagNetworkData")
  b <- load_annotation_bundle()
  testthat::expect_s3_class(b, "omicsbag_annotation_bundle")
  m <- resolve_feature_mapping(
    feature_names = c("RNA::TP53", "RNA::KRAS"),
    omics_groups = c("RNA::TP53" = "RNA", "RNA::KRAS" = "RNA"),
    feature_mapping = data.frame(
      feature_id = c("RNA::TP53", "RNA::KRAS"),
      omics_type = c("RNA", "RNA"),
      target_id = c("TP53", "KRAS"),
      target_id_type = c("symbol", "symbol"),
      stringsAsFactors = FALSE
    )
  )
  testthat::expect_true(all(m$mapping_status == "mapped"))
  testthat::expect_true(all(grepl("^ENSG", m$canonical_entity_id)))
})

testthat::test_that("450K one-to-many mapping is retained", {
  testthat::skip_if_not_installed("OmicsBagNetworkData")
  m <- resolve_feature_mapping(
    feature_names = "METH::cg00050873",
    omics_groups = c("METH::cg00050873" = "METH")
  )
  testthat::expect_equal(nrow(m), 2L)
  testthat::expect_setequal(m$target_id, c("ENSG00000233803", "ENSG00000234803"))
})

testthat::test_that("shared TargetScan families remain valid source relations", {
  testthat::skip_if_not_installed("OmicsBagNetworkData")
  b <- load_annotation_bundle()
  testthat::expect_silent(validate_annotation_bundle(b$path))
  m <- resolve_feature_mapping(
    feature_names = "MIRNA::hsa-let-7a-5p",
    omics_groups = c("MIRNA::hsa-let-7a-5p" = "MIRNA")
  )
  testthat::expect_equal(m$mapping_status, "mapped")
  source_map <- OmicsBag:::.omicsbag_source_feature_mapping(m, "TargetScan", b)
  testthat::expect_true(nrow(source_map) == 1L)
  testthat::expect_true(nzchar(source_map$source_id[[1L]]))
})
