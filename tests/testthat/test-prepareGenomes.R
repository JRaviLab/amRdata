# Regression tests for genome_id_file handling.
#
# PR #29: prepareGenomes() accepted a genome_id_file argument but hardcoded
# genome_id_file = NULL in its internal retrieveMetadata() call, so a
# user-supplied genome list was silently ignored via the wrapper (it worked
# only when calling retrieveMetadata() directly).

test_that("prepareGenomes() forwards genome_id_file to retrieveMetadata()", {
  captured <- new.env()
  base_dir <- tempfile("prepare-pass-through-")
  on.exit(unlink(base_dir, recursive = TRUE), add = TRUE)
  gfile <- tempfile(fileext = ".txt")
  writeLines(c("511145.12", "83333.111"), gfile)
  on.exit(unlink(gfile), add = TRUE)

  # Stub everything prepareGenomes() touches so we isolate the pass-through.
  # retrieveMetadata() records the genome_id_file it receives; .filterGenomes()
  # returns NULL so prepareGenomes() exits cleanly right after.
  local_mocked_bindings(
    retrieveMetadata = function(..., genome_id_file = NULL) {
      captured$gid <- genome_id_file
      invisible(NULL)
    },
    .filterGenomes = function(...) NULL,
    .manifest_git_info = function(...) list(available = FALSE),
    .package = "amRdata"
  )

  res <- prepareGenomes(
    user_bacs = "Shigella flexneri",
    base_dir = base_dir,
    genome_id_file = gfile,
    verbose = FALSE
  )

  expect_null(res)
  # Before the fix this was NULL (the bug); now it is the file path.
  expect_identical(captured$gid, gfile)
})

test_that("retrieveMetadata() errors on a missing genome_id_file", {
  missing <- file.path(tempdir(), "definitely_not_here_9f8a.txt")
  expect_error(
    retrieveMetadata(
      user_bacs = "x",
      genome_id_file = missing,
      verbose = FALSE
    ),
    "does not exist"
  )
})

test_that("genome_id_file parsing trims whitespace and drops blank lines", {
  # Mirrors the readLines/trimws/drop-empty/unique logic in retrieveMetadata().
  gfile <- tempfile(fileext = ".txt")
  writeLines(c("511145.12", "  83333.111  ", "", "   ", "511145.12"), gfile)
  on.exit(unlink(gfile), add = TRUE)

  ids <- readLines(gfile, warn = FALSE)
  ids <- trimws(ids)
  ids <- ids[ids != ""]
  ids <- unique(as.character(ids))

  expect_identical(ids, c("511145.12", "83333.111"))
})

test_that("prepareGenomes reports a sanitized FTPS failure and final counts", {
  skip_on_os("windows")
  base_dir <- tempfile("prepare-ftps-")
  dir.create(base_dir)
  on.exit(unlink(base_dir, recursive = TRUE), add = TRUE)

  curl <- file.path(base_dir, "curl")
  writeLines(c(
    "#!/bin/sh",
    "tls=no",
    'while [ "$#" -gt 0 ]; do',
    '  case "$1" in',
    "    --ssl-reqd) tls=yes ;;",
    "    --ftp-pasv|--ftp-ssl) exit 99 ;;",
    '    -o) shift; output="$1" ;;',
    "  esac",
    "  shift",
    "done",
    '[ "$tls" = yes ] || exit 99',
    'case "$output" in',
    '  */1.2.fna.tmp) echo "curl: (7) Could not connect to ftp://user:secret@example.test/path?token=123" >&2; exit 7 ;;',
    "esac",
    "exit 99"
  ), curl)
  Sys.chmod(curl, "0755")
  old_path <- Sys.getenv("PATH")
  on.exit(Sys.setenv(PATH = old_path), add = TRUE)
  Sys.setenv(PATH = paste(base_dir, old_path, sep = .Platform$path.sep))

  local_mocked_bindings(
    retrieveMetadata = function(...) list(),
    .filterGenomes = function(base_dir, user_bacs, ...) {
      paths <- .amr_dataset_paths(base_dir, user_bacs)
      con <- DBI::dbConnect(duckdb::duckdb(), dbdir = paths$working_duckdb)
      on.exit(DBI::dbDisconnect(con))
      DBI::dbWriteTable(con, "filtered", data.frame(genome.genome_id = "1.2"))
      list()
    },
    .manifest_git_info = function(...) list(available = FALSE),
    .package = "amRdata"
  )

  expect_message(
    expect_message(
      result <- prepareGenomes(
        user_bacs = "FTPS fixture", base_dir = base_dir,
        method = "ftp", num_workers = 1L, progress = FALSE, verbose = FALSE
      ),
      "attempted=1, successful=0, failed=1",
      fixed = TRUE
    ),
    "download.log",
    fixed = TRUE
  )
  expect_null(result)

  paths <- .amr_dataset_paths(base_dir, "FTPS fixture")
  expect_identical(list.files(paths$genomes), "download.log")
  log <- readLines(file.path(paths$genomes, "download.log"))
  expect_true(any(grepl("Pass 2: ok=0, still_fail=1", log, fixed = TRUE)))
  expect_identical(
    sub("^.*Example FTPS error", "Example FTPS error", grep("Example FTPS error", log, value = TRUE)),
    "Example FTPS error for 1.2.fna (curl exit status 7). curl: (7) Could not connect to [URL]"
  )
})
