test_that("buildDyadFeatureMap() errors when the DuckDB path does not exist", {
  expect_error(
    buildDyadFeatureMap(duckdb_path = tempfile(fileext = ".duckdb"))
  )
})

test_that("buildDyadFeatureMap() errors when no provenance manifest is found", {
  tmp_dir <- file.path(
    tempdir(),
    paste0("dyad-test-", as.integer(runif(1, 1, 1e6)))
  )

  work_dir <- file.path(tmp_dir, "work")
  dir.create(work_dir, recursive = TRUE)

  on.exit(
    unlink(tmp_dir, recursive = TRUE),
    add = TRUE
  )

  fake_db <- file.path(work_dir, "fake.duckdb")
  file.create(fake_db)

  expect_error(
    buildDyadFeatureMap(duckdb_path = fake_db),
    regexp = "provenance manifest"
  )
})

test_that(".buildDyadIDSQL() gives a non-NULL ID for paired and orphan dyads", {
  con <- DBI::dbConnect(duckdb::duckdb())
  on.exit(DBI::dbDisconnect(con, shutdown = TRUE), add = TRUE)

  ids <- DBI::dbGetQuery(
    con,
    paste0(
      "SELECT ", .buildDyadIDSQL(), " AS dyad FROM (VALUES ",
      "('P1', 'G1'), ('P2', NULL), (NULL, 'G3')) t(protein, gene)"
    )
  )$dyad

  expect_equal(ids, c("P1|G1", "P2|orphan", "orphan|G3"))
})

# TODO (Bioconductor): add an end-to-end test that runs buildDyadFeatureMap()
# against a small fixture DuckDB + manifest + annotation Parquets and checks the
# resulting edge list (source/target columns, dyad format, type prefixes).
