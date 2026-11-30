testthat::test_that("snapshot file discovery resolves exactly one matching file", {
  td <- tempfile("omicsbag_snapshot_")
  dir.create(td)
  on.exit(unlink(td, recursive = TRUE, force = TRUE), add = TRUE)
  writeLines("ok", file.path(td, "STRING_links.tsv"))
  path <- .resolve_snapshot_file(
    snapshot_dir = td,
    file_name = NULL,
    pattern = "STRING_links\\.tsv$",
    label = "STRING links"
  )
  testthat::expect_true(file.exists(path))
  testthat::expect_error(
    .resolve_snapshot_file(td, NULL, "missing\\.tsv$", "missing"),
    "Could not find"
  )
})
