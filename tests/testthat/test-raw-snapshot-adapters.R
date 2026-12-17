testthat::test_that("KEGG REST-style raw files are accepted", {
  root <- tempfile("kegg-")
  dir.create(root, recursive = TRUE)
  utils::write.table(
    data.frame(gene = c("hsa:7157", "hsa:1956"),
               pathway = c("path:hsa00010", "path:hsa04010")),
    file.path(root, "hsa_pathway_links.tsv"), sep = "\t",
    quote = FALSE, row.names = FALSE, col.names = FALSE
  )
  utils::write.table(
    data.frame(gene = c("hsa:7157", "hsa:1956"),
               description = c("TP53, tumor protein p53",
                               "EGFR, epidermal growth factor receptor")),
    file.path(root, "hsa_genes.tsv"), sep = "\t",
    quote = FALSE, row.names = FALSE, col.names = FALSE
  )

  result <- OmicsBag:::get_kegg_snapshot_prior(
    feature_names = c("TP53", "EGFR"),
    snapshot_dir = root,
    return_report = TRUE
  )

  testthat::expect_true(all(result$mapping$id_mapped))
  testthat::expect_true(all(is.finite(result$weights)))
  testthat::expect_identical(result$report$source, "KEGG")
})

testthat::test_that("TargetScan target-level raw file is accepted", {
  root <- tempfile("targetscan-")
  dir.create(root, recursive = TRUE)
  targetscan <- data.frame(
    `miR Family` = c("miR-21", "miR-21"),
    `Gene Symbol` = c("TP53", "PTEN"),
    `Cumulative weighted context++ score` = c(-0.42, -0.68),
    check.names = FALSE
  )
  utils::write.table(
    targetscan,
    file.path(root, "Predicted_Targets_Context_Scores.default_predictions.txt"),
    sep = "\t", quote = FALSE, row.names = FALSE
  )

  result <- OmicsBag:::get_targetscan_snapshot_prior(
    feature_names = "miR-21",
    snapshot_dir = root,
    feature_ids = "miR-21",
    return_report = TRUE
  )

  testthat::expect_true(result$mapping$id_mapped[[1L]])
  testthat::expect_true(is.finite(result$weights[[1L]]))
  testthat::expect_identical(result$report$source, "TargetScan")
})

testthat::test_that("Hetionet v1 TSV raw files are accepted", {
  root <- tempfile("hetionet-")
  dir.create(root, recursive = TRUE)
  tsv_dir <- file.path(root, "hetnet", "tsv")
  dir.create(tsv_dir, recursive = TRUE)
  utils::write.table(
    data.frame(
      id = c("Disease::DOID:123", "Gene::7157", "Gene::1956"),
      name = c("Test disease", "TP53", "EGFR"),
      kind = c("Disease", "Gene", "Gene")
    ), file.path(tsv_dir, "hetionet-v1.0-nodes.tsv"),
    sep = "\t", quote = FALSE, row.names = FALSE
  )
  edge_path <- gzfile(file.path(tsv_dir, "hetionet-v1.0-edges.sif.gz"), "wt")
  utils::write.table(
    data.frame(
      source = c("Disease::DOID:123", "Disease::DOID:123", "Gene::7157"),
      metaedge = c("DaG", "DaG", "GiG"),
      target = c("Gene::7157", "Gene::1956", "Gene::1956")
    ), edge_path, sep = "\t", quote = FALSE, row.names = FALSE
  )
  close(edge_path)

  seen <- character()
  result <- withCallingHandlers(OmicsBag:::get_hetionet_prior(
    feature_names = c("TP53", "EGFR"),
    hetionet_dir = root,
    disease_id = "Disease::DOID:123",
    return_report = TRUE
  ), warning = function(w) {
    msg <- conditionMessage(w)
    if (grepl("^Hetionet (direct|gene) metaedge", msg)) {
      seen <<- c(seen, msg)
      invokeRestart("muffleWarning")
    }
  })
  testthat::expect_setequal(seen, c(
    "Hetionet direct metaedge(s) absent and skipped: DdG, DuG",
    "Hetionet gene metaedge(s) absent and skipped: GcG"
  ))

  testthat::expect_true(all(result$mapping$id_mapped))
  testthat::expect_true(all(is.finite(result$weights)))
  testthat::expect_identical(result$report$source, "Hetionet")
})
