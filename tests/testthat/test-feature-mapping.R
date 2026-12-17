testthat::test_that("model and network prior accept a common feature mapping", {
  f <- names(formals(OmicsBag))
  testthat::expect_true(all(c("feature_mapping", "annotation_bundle") %in% f))
  nf <- names(formals(OmicsBag:::build_omics_network_prior))
  testthat::expect_true(all(c("feature_mapping", "annotation_bundle") %in% nf))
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

testthat::test_that("annotation cache follows changes to bundle contents", {
  path <- tempfile("annotation-")
  dir.create(path)
  on.exit(unlink(path, recursive = TRUE), add = TRUE)
  manifest <- file.path(path, "manifest.tsv")
  writeLines(c("bundle_schema_version\t1", "tax_id\t9606"), manifest)
  write_gz <- function(x, name) {
    con <- gzfile(file.path(path, name), "wt")
    on.exit(close(con), add = TRUE)
    utils::write.table(x, con, sep = "\t", row.names = FALSE, quote = FALSE)
  }
  write_gz(data.frame(canonical_gene_id = "g1", gene_symbol = "A", tax_id = 9606), "genes.tsv.gz")
  write_gz(data.frame(canonical_gene_id = "g1", xref_type = "symbol", xref_id = "A", ambiguous = FALSE), "gene_xref.tsv.gz")
  first <- load_annotation_bundle(path)
  testthat::expect_identical(load_annotation_bundle(path), first)
  write_gz(data.frame(canonical_gene_id = "g1", gene_symbol = "B", tax_id = 9606), "genes.tsv.gz")
  testthat::expect_identical(load_annotation_bundle(path)$genes$gene_symbol, "B")
  write_gz(data.frame(feature_id = "f1", canonical_gene_id = "g1", feature_type = "protein"), "feature_gene_map.tsv.gz")
  testthat::expect_equal(nrow(load_annotation_bundle(path)$feature_gene_map), 1L)
  unlink(file.path(path, "feature_gene_map.tsv.gz"))
  testthat::expect_null(load_annotation_bundle(path)$feature_gene_map)
})
