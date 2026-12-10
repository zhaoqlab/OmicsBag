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

testthat::test_that("snapshot discovery is strict and file-only", {
  find_snapshot <- getFromNamespace(".find_snapshot_file", "OmicsBag")
  resolve_snapshot <- getFromNamespace(".resolve_snapshot_file", "OmicsBag")
  snapshot_dir <- tempfile("omicsbag_snapshot_")
  dir.create(snapshot_dir)
  on.exit(unlink(snapshot_dir, recursive = TRUE, force = TRUE), add = TRUE)
  testthat::expect_error(
    find_snapshot(snapshot_dir, "^links[.]tsv$", "links"),
    "Could not find"
  )
  one <- file.path(snapshot_dir, "links.tsv")
  writeLines("source\\ttarget", one)
  testthat::expect_identical(
    resolve_snapshot(snapshot_dir, NULL, "^links[.]tsv$", "links"),
    normalizePath(one, winslash = "/", mustWork = TRUE)
  )
  dir.create(file.path(snapshot_dir, "links.tsv.directory"))
  file.copy(one, file.path(snapshot_dir, "links-copy.tsv"))
  testthat::expect_error(
    find_snapshot(snapshot_dir, "^links.*[.]tsv$", "links"),
    "Multiple links files"
  )
  testthat::expect_error(
    resolve_snapshot(snapshot_dir, "links.tsv.directory", "^links[.]tsv$", "links"),
    "must refer to a file"
  )
})
