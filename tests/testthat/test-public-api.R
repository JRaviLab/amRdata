test_that("the public API matches the documented migration", {
  exports <- getNamespaceExports("amRdata")
  current <- c(
    "extractPangenomeFeatures",
    "extractProteinFeatures",
    "annotateProteins",
    "cleanMetadata",
    "cleanGenomeData",
    "processGenomeFeatures"
  )
  previous <- c(
    "runPanaroo2Duckdb",
    "CDHIT2duckdb",
    "HMMER2duckdb",
    "cleanMetaData",
    "cleanData",
    "runDataProcessing"
  )
  expect_true(all(current %in% exports))
  expect_length(intersect(previous, exports), 0L)
  expect_false(any(startsWith(exports, ".")))
})

test_that("working table exports retain distinct character identifiers", {
  root <- tempfile("export-")
  dir.create(file.path(root, "work"), recursive = TRUE)
  on.exit(unlink(root, recursive = TRUE), add = TRUE)
  db <- file.path(root, "work", "demo.duckdb")
  con <- DBI::dbConnect(duckdb::duckdb(), db)
  ids <- c("100.10", "100.100")
  DBI::dbWriteTable(con, "metadata", data.frame(genome_id = ids))
  DBI::dbWriteTable(con, "other", data.frame(n = 1))
  DBI::dbDisconnect(con, shutdown = TRUE)

  result <- exportTables(db, export_formats = "parquet", verbose = FALSE)
  expect_identical(result$tables, "metadata")
  expect_equal(result$export_dir, normalizePath(file.path(root, "exports")))
  saved <- arrow::read_parquet(result$files[["metadata.parquet"]])
  expect_identical(saved$genome_id, ids)
})
