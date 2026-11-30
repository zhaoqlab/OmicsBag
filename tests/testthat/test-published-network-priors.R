testthat::test_that("Opsahl generalized weighted degree uses the published formula", {
  interactions <- data.frame(
    source = c("A", "A"),
    target = c("B", "C"),
    weight = c(0.25, 1),
    stringsAsFactors = FALSE
  )
  fit <- OmicsBag:::get_network_prior(
    feature_names = c("A", "B", "C"),
    interactions = interactions,
    weight_col = "weight",
    edge_mode = "undirected",
    centrality_alpha = 0.5,
    return_report = TRUE
  )
  expected <- c(A = sqrt(2 * 1.25), B = 0.5, C = 1)
  testthat::expect_equal(fit$scores[names(expected)], expected, tolerance = 1e-12)
  testthat::expect_identical(
    fit$report$score_method, "opsahl_generalized_weighted_degree"
  )
})

testthat::test_that("PADOG pathway specificity decreases with pathway frequency", {
  memberships <- data.frame(
    gene = c("A", "B", "B", "C", "C", "C"),
    set = c("P1", "P1", "P2", "P1", "P2", "P3"),
    stringsAsFactors = FALSE
  )
  out <- .padog_gene_specificity_scores(memberships)
  testthat::expect_equal(as.numeric(out$frequency[c("A", "B", "C")]), c(1, 2, 3))
  testthat::expect_gt(out$score[["A"]], out$score[["B"]])
  testthat::expect_gt(out$score[["B"]], out$score[["C"]])
  testthat::expect_equal(out$score[["A"]], 2, tolerance = 1e-12)
  testthat::expect_equal(out$score[["C"]], 1, tolerance = 1e-12)
})

testthat::test_that("TargetScan context++ conversion follows predicted repression scale", {
  score <- c(-1, -0.5, 0)
  observed <- .targetscan_context_repression(score)
  expected <- pmax(0, 1 - 2^score)
  testthat::expect_equal(observed, expected, tolerance = 1e-12)
  testthat::expect_true(all(diff(observed) < 0))
})

testthat::test_that("DWPC path degree product uses endpoint degree damping", {
  degrees <- c(2, 8, 4, 1)
  observed <- .dwpc_path_degree_product(degrees, damping = 0.4)
  expected <- prod(degrees)^(-0.4)
  testthat::expect_equal(observed, expected, tolerance = 1e-12)
})

testthat::test_that("only supported network scoring interfaces are public", {
  core_formals <- names(formals(get_network_prior))
  string_formals <- names(formals(get_string_snapshot_prior))
  kegg_formals <- names(formals(get_kegg_snapshot_prior))
  reactome_formals <- names(formals(get_reactome_snapshot_prior))
  hetionet_formals <- names(formals(get_hetionet_prior))

  testthat::expect_false("score_method" %in% core_formals)
  testthat::expect_false("pathway_size_power" %in% kegg_formals)
  testthat::expect_false("pathway_size_power" %in% reactome_formals)
  testthat::expect_false("zero_evidence_action" %in% string_formals)
  testthat::expect_false("mode" %in% hetionet_formals)
  testthat::expect_false("generic_metaedges" %in% hetionet_formals)
  testthat::expect_false("propagation_decay" %in% hetionet_formals)
  testthat::expect_true("disease_id" %in% hetionet_formals)
  testthat::expect_true("dwpc_damping" %in% hetionet_formals)
})

testthat::test_that("automatic network profiles are frozen and Hetionet is opt-in", {
  expected <- list(
    RNA = c(STRING = 0.50, Reactome = 0.50),
    PROTEIN = c(STRING = 1/3, SIGNOR = 1/3, Reactome = 1/3),
    PHOSPHOPROTEIN = c(SIGNOR = 0.50, STRING = 0.50),
    MIRNA = numeric(),
    METHYLATION = c(STRING = 0.50, Reactome = 0.50),
    CNV = c(STRING = 0.50, Reactome = 0.50),
    MUTATION = c(STRING = 0.50, Reactome = 0.50)
  )
  for (omics in names(expected)) {
    profile <- omicsbag_network_defaults(omics)
    testthat::expect_false("Hetionet" %in% profile$source)
    observed <- stats::setNames(profile$default_weight, profile$source)
    if (!length(expected[[omics]])) {
      testthat::expect_length(observed, 0L)
    } else {
      testthat::expect_equal(observed[names(expected[[omics]])], expected[[omics]], tolerance = 1e-12)
    }
  }
  testthat::expect_equal(nrow(omicsbag_network_defaults("METABOLOMICS")), 0L)
})

testthat::test_that("CNV and mutation aliases resolve to gene-level default profiles", {
  testthat::expect_identical(omicsbag_network_defaults("CNA")$omics_type, rep("CNV", 2L))
  testthat::expect_identical(omicsbag_network_defaults("MUT")$omics_type, rep("MUTATION", 2L))
})


testthat::test_that("PADOG frequencies are winsorized at the 99th percentile exactly", {
  genes <- paste0("G", seq_len(101))
  freq <- c(rep(1L, 99L), 20L, 100L)
  memberships <- do.call(rbind, lapply(seq_along(genes), function(i) {
    data.frame(
      gene = rep(genes[i], freq[i]),
      set = paste0("P", seq_len(freq[i])),
      stringsAsFactors = FALSE
    )
  }))
  out <- .padog_gene_specificity_scores(memberships)
  q99 <- as.numeric(stats::quantile(out$frequency, 0.99, names = FALSE, type = 7))
  testthat::expect_equal(out$cap_99, q99, tolerance = 1e-12)
  testthat::expect_lte(max(as.numeric(out$adjusted_frequency)), q99 + 1e-12)
  testthat::expect_equal(as.numeric(out$adjusted_frequency[["G101"]]), q99, tolerance = 1e-12)
})
