#' Refresh phenotype metadata in a full ORB
#'
#' Apply the installed drug lookup tables to the original phenotype records
#' and selected genomes retained in a full amRdata ORB. The new ORB contains
#' the existing feature files, rebuilt metadata and reports, and a provenance
#' record for the refresh. Existing model runs belong to the original ORB.
#'
#' @param orb_dir Path to a completed full amRdata ORB.
#' @param out_dir Path to a new `orb` directory. Its parent must exist.
#' @return Invisibly, the new ORB and manifest paths.
#' @export
refreshORBMetadata <- function(orb_dir, out_dir) {
  orb_dir <- normalizePath(orb_dir, winslash = "/", mustWork = TRUE)
  if (basename(orb_dir) != "orb" || basename(out_dir) != "orb") {
    stop("Source and destination directories must be named 'orb'.", call. = FALSE)
  }
  parent <- normalizePath(dirname(out_dir), winslash = "/", mustWork = TRUE)
  if (identical(parent, orb_dir) || startsWith(parent, paste0(orb_dir, "/"))) {
    stop("The destination must be outside the source ORB.", call. = FALSE)
  }
  out_dir <- file.path(parent, "orb")
  if (file.exists(out_dir) || isTRUE(nzchar(Sys.readlink(out_dir), keepNA = TRUE))) {
    stop("Destination already exists: ", out_dir, call. = FALSE)
  }
  database <- list.files(orb_dir, pattern = "_parquet[.]duckdb$", full.names = TRUE)
  if (length(database) != 1L || file.exists(paste0(database, ".wal"))) {
    stop("Expected one completed ORB database with no pending WAL.", call. = FALSE)
  }
  source_manifest <- .manifest_find_latest(database)
  if (is.null(source_manifest)) stop("No successful ORB manifest found.", call. = FALSE)

  source <- jsonlite::read_json(source_manifest)
  .manifest_validate(source)
  artifact <- source$artifacts$amRml_input
  producer <- Find(function(run) identical(run$run_id, artifact$producer_run_id), source$runs)
  exported <- .manifest_prior_stage(producer, "clean_metadata_and_export")
  if (!identical(artifact$status, "ready") || !identical(producer$status, "success") ||
      !identical(exported$status, "success")) {
    stop("The ORB must declare a successful amRml input.", call. = FALSE)
  }
  names <- vapply(exported$outputs, function(file) {
    basename(chartr("\\", "/", file$path))
  }, character(1L))
  required <- c(basename(database), "metadata.parquet", "original_metadata.parquet",
                "selected_genomes.parquet", "gene_count.parquet", "protein_count.parquet")
  if (anyDuplicated(names) || !all(required %in% names)) {
    stop("The manifest must describe a full ORB with original metadata and its cohort.", call. = FALSE)
  }

  # Reports are regenerated from the refreshed metadata.
  reports <- c("amr_metadata_summary.md", "amRdata_exploratory_plots.pdf")
  payload <- exported$outputs[!names %in% reports]
  files <- file.path(orb_dir, names[!names %in% reports])
  for (i in seq_along(files)) {
    entry <- payload[[i]]
    path <- files[[i]]
    if (!isTRUE(file.info(path)$isdir == FALSE) ||
        !isTRUE(file.info(path)$size == entry$size_bytes) ||
        (!is.null(entry$md5) && !identical(unname(tools::md5sum(path)), entry$md5))) {
      stop("ORB file differs from the manifest: ", path, call. = FALSE)
    }
  }

  staging <- tempfile(".amr-metadata-refresh-", tmpdir = parent)
  staged_orb <- file.path(staging, "orb")
  if (!dir.create(staged_orb, recursive = TRUE)) stop("Could not create staging directory.")
  on.exit(unlink(staging, recursive = TRUE), add = TRUE)
  copied <- files[basename(files) != "metadata.parquet"]
  if (!all(file.copy(copied, staged_orb))) stop("Could not copy ORB files.", call. = FALSE)

  evidence <- .amr_resolve_evidence_mode(database, exported$parameters$evidence_mode)
  local({
    raw <- arrow::read_parquet(file.path(staged_orb, "original_metadata.parquet"))
    cohort <- arrow::read_parquet(file.path(staged_orb, "selected_genomes.parquet"))
    if (!"genome_id" %in% names(cohort) || !nrow(cohort) ||
        anyNA(cohort$genome_id) || anyDuplicated(cohort$genome_id)) {
      stop("Invalid selected genome cohort.", call. = FALSE)
    }
    con <- DBI::dbConnect(duckdb::duckdb())
    on.exit(DBI::dbDisconnect(con, shutdown = TRUE))
    DBI::dbWriteTable(con, "metadata", as.data.frame(raw))
    .cleanORBMetadata(con, cohort["genome_id"], evidence)
    metadata <- DBI::dbReadTable(con, "cleaned_metadata")
    if (!nrow(metadata)) stop("The refreshed metadata has no phenotype labels.", call. = FALSE)
    .write_compressed_parquet(metadata, file.path(staged_orb, "metadata.parquet"))
  })

  staged_db <- file.path(staged_orb, basename(database))
  local({
    con <- .amr_connect_dataset_db(staged_db)
    on.exit(DBI::dbDisconnect(con))
    DBI::dbExecute(con, paste("CREATE OR REPLACE VIEW metadata AS",
      "SELECT * FROM read_parquet('metadata.parquet')"))
    for (relation in DBI::dbListTables(con)) {
      DBI::dbGetQuery(con, paste("SELECT * FROM", DBI::dbQuoteIdentifier(con, relation), "LIMIT 0"))
    }
  })
  regenerated <- writeMetadataReports(staged_db, out_path = staged_orb)

  # Carry forward the source history and declare a new producer for this copy.
  manifest_path <- file.path(staged_orb, paste0("manifest_", .manifest_run_id(), ".json"))
  source_id <- source$manifest_id
  source$manifest_id <- tools::file_path_sans_ext(basename(manifest_path))
  source$manifest_created_at <- as.character(Sys.time())
  source$dataset$duckdb <- NULL
  source$artifacts <- list()
  jsonlite::write_json(source, manifest_path, auto_unbox = TRUE, pretty = TRUE, null = "null")
  manifest <- .manifest_resume(manifest_path)
  run_id <- manifest$manifest$runs[[manifest$run_index]]$run_id
  refs <- c("clean_drug", "drug_class", "drug_abbr", "class_abbr", "cleaned_bvbrc_countries")
  ref_file <- file.path(staging, "references.rds")
  saveRDS(lapply(refs, function(name) getExportedValue("amRdata", name)), ref_file, version = 3)
  manifest <- .manifest_stage(
    manifest, name = "clean_metadata_and_export", status = "success",
    parameters = list(evidence_mode = evidence, source_manifest_id = source_id,
                      source_producer_run_id = producer$run_id, reference_data = refs,
                      reference_md5 = unname(tools::md5sum(ref_file))),
    inputs = c(source_manifest, file.path(orb_dir, required[3:4])),
    outputs = c(file.path(staged_orb, basename(files)), regenerated),
    message = "Refreshed phenotype metadata with the installed lookup tables and reused feature files."
  )
  stage <- manifest$manifest$runs[[manifest$run_index]]$stages[[1L]]
  stage$outputs <- lapply(stage$outputs, function(file) {
    file$path <- basename(file$path)
    file
  })
  manifest$manifest$runs[[manifest$run_index]]$stages[[1L]] <- stage
  artifact$producer_run_id <- run_id
  artifact$directory <- "."
  artifact$path_mode <- "relative_to_manifest"
  artifact$parquet_duckdb <- basename(database)
  artifact$metadata_parquet <- "metadata.parquet"
  artifact$status <- artifact$updated_at <- NULL
  manifest <- .manifest_artifact(manifest, "amRml_input", "ready", artifact)
  .manifest_finish(manifest, status = "success")

  if (file.exists(out_dir) || !file.rename(staged_orb, out_dir)) {
    stop("Could not publish refreshed ORB: ", out_dir, call. = FALSE)
  }
  invisible(list(orb_dir = out_dir, manifest_path = file.path(out_dir, basename(manifest_path))))
}
