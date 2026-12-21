test_that("Panaroo imports gene presence rows larger than DuckDB's default limit", {
  directory <- withr::local_tempdir()
  database <- file.path(directory, "panaroo.duckdb")
  con <- DBI::dbConnect(duckdb::duckdb(), database)
  DBI::dbDisconnect(con, shutdown = TRUE)

  annotation <- strrep("a", 2100000L)
  writeLines(
    c("Gene,Non-unique Gene name,Annotation,X123.45.PATRIC",
      paste0('g1,,"', annotation, '",p1;p2_pseudo')),
    file.path(directory, "gene_presence_absence.csv")
  )
  writeLines(c("Gene\tX123.45.PATRIC", "s1\t1"),
             file.path(directory, "struct_presence_absence.Rtab"))

  expect_true(.importPanarooTables(directory, database))

  con <- DBI::dbConnect(duckdb::duckdb(), database, read_only = TRUE)
  withr::defer(DBI::dbDisconnect(con, shutdown = TRUE))
  expect_equal(DBI::dbGetQuery(con, "SELECT length(Annotation) AS n FROM gene_names")$n, nchar(annotation))
  expect_equal(DBI::dbReadTable(con, "gene_count"),
               data.frame(genome_id = "123.45", gene = "g1", value = 2L))
  expect_equal(sort(DBI::dbReadTable(con, "genome_gene_protein")$protein_ids), c("p1", "p2"))
  expect_equal(DBI::dbReadTable(con, "gene_struct"),
               data.frame(genome_id = "123.45", struct = "s1", value = 1L))
})
