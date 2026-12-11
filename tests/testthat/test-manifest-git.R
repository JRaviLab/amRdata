test_that("manifest Git discovery is quiet outside a checkout", {
  skip_if(!nzchar(Sys.which("git")), "Git is unavailable")
  base_dir <- tempfile("manifest-git-")
  dir.create(base_dir)
  on.exit(unlink(base_dir, recursive = TRUE))

  expect_no_warning(info <- .manifest_git_info(base_dir))
  expect_identical(info, list(available = TRUE, repository = FALSE))
})

test_that("amRdata source provenance captures the checkout commit and dirty status", {
  git <- Sys.which("git")
  skip_if(!nzchar(git), "Git is unavailable")
  checkout <- tempfile("amRdata checkout ")
  dir.create(checkout)
  on.exit(unlink(checkout, recursive = TRUE))
  run_git <- function(args, ...) {
    system2(git, c("-C", shQuote(checkout), args), ...)
  }
  expect_identical(run_git(c("init", "--quiet")), 0L)
  tracked <- file.path(checkout, "DESCRIPTION")
  writeLines("Package: amRdata", tracked)
  expect_identical(run_git(c("add", "DESCRIPTION")), 0L)
  expect_identical(run_git(c(
    "-c", "user.name=amRdata-test", "-c", "user.email=test@example.invalid",
    "-c", "commit.gpgsign=false", "commit", "-qm", "fixture"
  )), 0L)
  commit <- run_git(c("rev-parse", "HEAD"), stdout = TRUE)
  expect_identical(
    .manifest_amrdata_source(checkout),
    list(type = "checkout", commit = commit, dirty = FALSE)
  )
  writeLines(c("Package: amRdata", "Version: 0.0.1"), tracked)
  expect_identical(
    .manifest_amrdata_source(checkout),
    list(type = "checkout", commit = commit, dirty = TRUE)
  )
})

test_that("installed amRdata source comes from the installed package metadata", {
  library_path <- tempfile("manifest-library-")
  package_path <- file.path(library_path, "amRdata")
  dir.create(file.path(package_path, "Meta"), recursive = TRUE)
  on.exit(unlink(library_path, recursive = TRUE))
  metadata_path <- file.path(package_path, "Meta", "package.rds")
  write_metadata <- function(...) {
    saveRDS(list(DESCRIPTION = c(Package = "amRdata", Version = "0.0.1", ...)), metadata_path)
  }
  local_mocked_bindings(.manifest_git_info = function(...) stop("unexpected Git probe"))

  remote_sha <- strrep("a", 40L)
  github_sha <- strrep("b", 40L)
  write_metadata(RemoteSha = remote_sha, GithubSHA1 = github_sha)
  expect_identical(.manifest_amrdata_source(package_path), list(type = "installed", build_sha = remote_sha))
  write_metadata(GithubSHA1 = github_sha)
  expect_identical(.manifest_amrdata_source(package_path), list(type = "installed", build_sha = github_sha))
  write_metadata()
  expect_identical(.manifest_amrdata_source(package_path), list(type = "installed", build_sha = NA_character_))
})

test_that("source provenance is added to new runs without changing schema 1 history", {
  base_dir <- tempfile("manifest-data-")
  dir.create(base_dir)
  on.exit(unlink(base_dir, recursive = TRUE))
  manifest_path <- file.path(base_dir, "manifest.json")
  duckdb_path <- file.path(base_dir, "dataset.duckdb")
  source <- list(type = "checkout", commit = strrep("a", 40L), dirty = TRUE)
  local_mocked_bindings(.manifest_amrdata_source = function() source)

  .manifest_start(manifest_path, "dataset", duckdb_path, base_dir = base_dir)
  manifest <- jsonlite::read_json(manifest_path)
  expect_true(.manifest_validate(manifest))
  expect_identical(manifest$runs[[1L]]$amRdata_source, source)

  # Older ORBs have run records without amRdata_source.
  manifest$runs[[1L]]$amRdata_source <- NULL
  manifest$runs[[1L]]$status <- "success"
  jsonlite::write_json(manifest, manifest_path, auto_unbox = TRUE, null = "null")
  legacy <- jsonlite::read_json(manifest_path)

  .manifest_resume(manifest_path, base_dir = base_dir)
  resumed <- jsonlite::read_json(manifest_path)
  expect_identical(resumed$schema_version, legacy$schema_version)
  expect_identical(resumed$runs[[1L]], legacy$runs[[1L]])
  expect_identical(resumed$runs[[2L]]$amRdata_source, source)
  expect_true(.manifest_validate(resumed))
})
