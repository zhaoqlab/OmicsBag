testthat::test_that("custom source constructor accepts canonical interaction data", {
  edges <- data.frame(
    source_id = c("A", "A", "B"),
    target_id = c("B", "C", "C"),
    weight = c(0.9, 0.8, 0.7),
    stringsAsFactors = FALSE
  )
  src <- omicsbag_custom_source(edges, evidence_type = "interaction")
  testthat::expect_s3_class(src, "omicsbag_custom_source")
  testthat::expect_identical(src$evidence_type, "interaction")
  testthat::expect_identical(src$evidence_class, "interaction")
  testthat::expect_true(all(c("source_id", "target_id", "weight") %in% names(src$data)))
})

testthat::test_that("column remapping and headerless text are supported", {
  f <- tempfile(fileext = ".txt")
  writeLines(c("A\tB\t0.9", "B\tC\t0.8"), f)
  src <- omicsbag_custom_source(
    f, evidence_type = "interaction", header = FALSE, delimiter = "\t",
    columns = c(source_id = "V1", target_id = "V2", weight = "V3")
  )
  testthat::expect_equal(nrow(src$data), 2L)
  testthat::expect_equal(src$data$source_id, c("A", "B"))
})

testthat::test_that("CSV and JSON custom sources are supported", {
  csv <- tempfile(fileext = ".csv")
  utils::write.csv(data.frame(gene = c("A", "B"), pathway = c("P1", "P1")),
                   csv, row.names = FALSE)
  p <- omicsbag_custom_source(
    csv, evidence_type = "pathway",
    columns = c(feature_id = "gene", set_id = "pathway")
  )
  testthat::expect_identical(p$input_format, "csv")

  json <- tempfile(fileext = ".json")
  writeLines(
    '{"edges":[{"p1":"A","p2":"B","w":0.9},{"p1":"B","p2":"C","w":0.8}]}',
    json
  )
  j <- omicsbag_custom_source(
    json, evidence_type = "interaction", json_key = "edges",
    columns = c(source_id = "p1", target_id = "p2", weight = "w")
  )
  testthat::expect_identical(j$input_format, "json")
  testthat::expect_equal(nrow(j$data), 2L)
})



testthat::test_that("GMT pathway files are converted to memberships", {
  gmt <- tempfile(fileext = ".gmt")
  writeLines(c("SET1\tdesc\tA\tB", "SET2\tdesc\tB\tC"), gmt)
  src <- omicsbag_custom_source(gmt, evidence_type = "pathway")
  testthat::expect_identical(src$input_format, "gmt")
  testthat::expect_setequal(unique(src$data$set_id), c("SET1", "SET2"))
  testthat::expect_true(all(c("feature_id", "set_id") %in% names(src$data)))
})

testthat::test_that("generic pathway prior uses PADOG-style specificity", {
  memberships <- data.frame(
    feature_id = c("A", "A", "B", "C"),
    set_id = c("P1", "P2", "P1", "P2"),
    stringsAsFactors = FALSE
  )
  out <- OmicsBag:::get_pathway_prior(
    feature_names = c("fa", "fb", "fc"),
    memberships = memberships,
    feature_ids = c(fa = "A", fb = "B", fc = "C"),
    return_report = TRUE
  )
  testthat::expect_true(all(is.finite(out$weights)))
  testthat::expect_identical(out$report$score_method,
                             "padog_gene_frequency_specificity")
})

testthat::test_that("generic regulatory and feature-score priors are explicit", {
  reg <- data.frame(
    regulator_id = c("R1", "R1", "R2"),
    target_id = c("T1", "T2", "T1"),
    score = c(-0.5, -0.3, -0.1),
    stringsAsFactors = FALSE
  )
  rout <- OmicsBag:::get_regulatory_score_prior(
    feature_names = c("x1", "x2"), regulatory_scores = reg,
    feature_ids = c(x1 = "R1", x2 = "R2"), score_direction = "lower",
    return_report = TRUE
  )
  testthat::expect_identical(rout$report$score_direction, "lower")
  testthat::expect_true(rout$weights[["x1"]] > rout$weights[["x2"]])

  fs <- data.frame(feature_id = c("A", "B"), score = c(1, 5))
  fout <- OmicsBag:::get_feature_score_prior(
    feature_names = c("a", "b"), feature_scores = fs,
    feature_ids = c(a = "A", b = "B"), return_report = TRUE
  )
  testthat::expect_true(fout$weights[["b"]] > fout$weights[["a"]])
})

testthat::test_that("custom mode combines custom sources without manual weights", {
  ppi <- omicsbag_custom_source(
    data.frame(source_id = c("A", "B"), target_id = c("B", "C")),
    evidence_type = "interaction", id_type = "target_id"
  )
  sets <- omicsbag_custom_source(
    data.frame(feature_id = c("A", "B", "C"), set_id = c("P1", "P1", "P2")),
    evidence_type = "pathway", id_type = "target_id"
  )
  mapping <- data.frame(
    feature_id = c("A", "B", "C"), omics_type = "RNA",
    target_id = c("A", "B", "C"), target_id_type = "target_id",
    stringsAsFactors = FALSE
  )
  out <- OmicsBag:::build_omics_network_prior(
    feature_names = c("A", "B", "C"), omics_type = "RNA",
    network_mode = "custom",
    custom_sources = list(ppi = ppi, pathways = sets),
    feature_mapping = mapping,
    network_min_coverage = 0,
    return_report = TRUE
  )
  testthat::expect_true(all(is.finite(out$weights)))
  kept <- out$source_summary[out$source_summary$status == "retained", , drop = FALSE]
  testthat::expect_setequal(kept$source, c("ppi", "pathways"))
  testthat::expect_equal(sum(kept$effective_weight), 1)
})

testthat::test_that("custom regulatory_score source requires explicit score direction", {
  reg <- data.frame(
    regulator_id = c("R1", "R2"), target_id = c("T1", "T1"),
    score = c(-0.5, -0.1), stringsAsFactors = FALSE
  )
  testthat::expect_error(
    omicsbag_custom_source(reg, evidence_type = "regulatory_score"),
    "requires explicit score_direction"
  )
  src <- omicsbag_custom_source(
    reg, evidence_type = "regulatory_score", score_direction = "lower"
  )
  testthat::expect_identical(src$score_direction, "lower")
})

testthat::test_that("evidence class can differ from evidence type without changing schema", {
  edges <- data.frame(source_id = "A", target_id = "B", weight = 0.8)
  src <- omicsbag_custom_source(
    edges, evidence_type = "interaction", evidence_class = "signaling"
  )
  testthat::expect_identical(src$evidence_type, "interaction")
  testthat::expect_identical(src$evidence_class, "signaling")
})

testthat::test_that("JSON object keyed by record IDs is supported", {
  f <- tempfile(fileext = ".json")
  writeLines(
    '{"e1":{"a":"A","b":"B","w":0.9},"e2":{"a":"B","b":"C","w":0.8}}',
    f
  )
  src <- omicsbag_custom_source(
    f, evidence_type = "interaction",
    columns = c(source_id = "a", target_id = "b", weight = "w")
  )
  testthat::expect_equal(nrow(src$data), 2L)
  testthat::expect_true(".json_record_id" %in% names(src$data))
})

testthat::test_that("JSONL and explicit MITAB aliases are accepted", {
  f <- tempfile(fileext = ".jsonl")
  writeLines(c(
    '{"a":"A","b":"B","w":0.9}',
    '{"a":"B","b":"C","w":0.8}'
  ), f)
  src <- omicsbag_custom_source(
    f, evidence_type = "interaction",
    columns = c(source_id = "a", target_id = "b", weight = "w")
  )
  testthat::expect_identical(src$input_format, "jsonl")
  testthat::expect_equal(nrow(src$data), 2L)

  tab <- tempfile(fileext = ".txt")
  writeLines(c("A\tB", "B\tC"), tab)
  mitab <- omicsbag_custom_source(
    tab, evidence_type = "interaction", format = "mitab", header = FALSE,
    columns = c(source_id = "V1", target_id = "V2")
  )
  testthat::expect_equal(nrow(mitab$data), 2L)
})


testthat::test_that("regulatory is not an accepted generic evidence type", {
  reg <- data.frame(regulator_id = "R1", target_id = "T1", score = -0.5)
  testthat::expect_error(
    omicsbag_custom_source(reg, evidence_type = "regulatory", score_direction = "lower"),
    "renamed to 'regulatory_score'"
  )
})

testthat::test_that("binary directed regulatory networks use interaction semantics", {
  edges <- data.frame(source_id = c("TF1", "TF1"), target_id = c("G1", "G2"))
  src <- omicsbag_custom_source(
    edges, evidence_type = "interaction", evidence_class = "regulatory",
    edge_mode = "directed", direction = "out"
  )
  testthat::expect_identical(src$evidence_type, "interaction")
  testthat::expect_identical(src$evidence_class, "regulatory")
  testthat::expect_identical(src$edge_mode, "directed")
  testthat::expect_identical(src$direction, "out")
})

testthat::test_that("user feature mapping without target_id_type warns and falls back to auto", {
  testthat::expect_warning(
    m <- resolve_feature_mapping(
      feature_names = c("RNA::TP53"), omics_type = "RNA",
      feature_mapping = data.frame(
        feature_id = "RNA::TP53", omics_type = "RNA", target_id = "TP53",
        stringsAsFactors = FALSE
      )
    ),
    "target_id_type='auto'"
  )
  testthat::expect_identical(m$target_id_type, "auto")
})

