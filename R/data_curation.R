#' Tiny helper function of AMR method definitions used for BV-BRC AMR evidence
#' parsing. This is used by both the CLI and API metadata download paths when
#' evaluating which genomes have lab-verified AMR phenotypes.
#' @keywords internal
.amr_lab_methods <- function() {
  c(
    "Disk diffusion",
    "MIC",
    "Broth dilution",
    "Agar dilution",
    "Biofosun Gram-positive panels broth dilution",
    "Vitek_2-P607_card",
    "cation-adjusted Mueller-Hinton broth",
    "gradient_diffusion",
    "kirby-bauer_disc_diffusion"
  )
}

#' Relabel AMR evidence and keep rows allowed by an evidence mode
#'
#' Shared by `.filterGenomes()` and `cleanMetaData()` so genome selection and
#' phenotype cleaning use the same rule. Evidence is first relabeled from the
#' laboratory typing method, then rows are kept by `evidence_mode`:
#' `lab_only`, `comp_only`, `lab_or_comp` (lab or comp evidence; if evidence is
#' NA/blank, a typing method or computational method must be present), or
#' `any` (no filtering).
#' @keywords internal
.amr_filter_evidence <- function(md,
                                 evidence_mode = c("lab_only", "lab_or_comp", "comp_only", "any")) {
  evidence_mode <- match.arg(evidence_mode)

  typing <- md[["genome_drug.laboratory_typing_method"]]
  # The CLI metadata download does not fetch computational_method
  comp_method <- if ("genome_drug.computational_method" %in% names(md)) {
    md[["genome_drug.computational_method"]]
  } else {
    rep(NA_character_, nrow(md))
  }
  filled <- function(x) !is.na(x) & nzchar(trimws(x))

  md[["genome_drug.evidence"]] <- dplyr::case_when(
    typing %in% .amr_lab_methods() ~ "Laboratory Method",
    typing == "Computational Prediction" ~ "Computational Method",
    TRUE ~ md[["genome_drug.evidence"]]
  )
  evidence <- md[["genome_drug.evidence"]]

  keep <- switch(
    evidence_mode,
    lab_only = evidence %in% "Laboratory Method",
    comp_only = evidence %in% "Computational Method" |
      filled(comp_method) |
      typing %in% "Computational Prediction",
    lab_or_comp = evidence %in% c("Laboratory Method", "Computational Method") |
      (!filled(evidence) & (filled(typing) | filled(comp_method))),
    any = rep(TRUE, nrow(md))
  )

  md[keep, , drop = FALSE]
}

#' Helps tag genomes with their AMR evidence for parsing
#' @keywords internal
.create_amr_tagged_view <- function(con) {
  lab_methods <- .amr_lab_methods()
  lab_list_sql <- paste(DBI::dbQuoteString(con, lab_methods), collapse = ", ")
  comp_str_sql <- DBI::dbQuoteString(con, "Computational Method")

  DBI::dbExecute(
    con,
    sprintf(
      "CREATE OR REPLACE VIEW amr_phenotype_tagged AS
       SELECT
         *,
         CASE WHEN \"genome_drug.laboratory_typing_method\" IN (%s) THEN 1 ELSE 0 END AS is_lab_row,
         CASE WHEN
           (\"genome_drug.evidence\" = %s)
           OR (COALESCE(\"genome_drug.computational_method\", '') <> '')
           OR (\"genome_drug.laboratory_typing_method\" = 'Computational Prediction')
         THEN 1 ELSE 0 END AS is_comp_row
       FROM amr_phenotype",
      lab_list_sql, comp_str_sql
    )
  )
}

#' Download one complete BV-BRC genome file set
#'
#' Downloads the nucleotide FASTA, protein FASTA, and GFF files for one BV-BRC
#' genome over FTPS. Downloads are first written to temporary files and are
#' retained only when the transfer succeeds and provides complete files.
#'
#' @param genomeID Character. BV-BRC genome ID.
#' @param out_dir Character. Directory where genome files should be written.
#' @param connect_timeout Integer. Maximum time in seconds allowed to establish
#'   the FTPS connection. Default: `10`.
#' @param max_time Integer. Maximum total transfer time in seconds for each
#'   file. Default: `30`.
#' @param speed_time Integer. Number of seconds over which the minimum transfer
#'   speed is evaluated. Default: `30`.
#' @param speed_limit Integer. Minimum accepted transfer speed in bytes per
#'   second. Default: `2048`.
#' @param min_bytes Integer. Minimum file size considered a valid download.
#'   Default: `100`.
#' @param skip_existing Logical. Reuse complete local files. If FALSE, refresh
#'   files on both download passes. Default: TRUE.
#'
#' @return A list with a logical `ok` field and an optional error message.
#' @keywords internal
.ftps_download_one <- function(genomeID, out_dir,
                               connect_timeout = 10L,
                               max_time = 30L,
                               speed_time = 30L,
                               speed_limit = 2048L,
                               min_bytes = 100L,
                               skip_existing = TRUE) {
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

  exts <- c(".fna", ".PATRIC.faa", ".PATRIC.gff")
  for (ext in exts) {
    dest <- file.path(out_dir, paste0(genomeID, ext))
    dest_tmp <- paste0(dest, ".tmp")

    if (isTRUE(skip_existing) && file.exists(dest) && file.info(dest)$size > min_bytes) next
    if (file.exists(dest) && file.info(dest)$size == 0) try(unlink(dest), silent = TRUE)
    if (file.exists(dest_tmp)) try(unlink(dest_tmp), silent = TRUE)

    url <- sprintf("ftp://ftp.bv-brc.org/genomes/%s/%s%s", genomeID, genomeID, ext)

    args <- c(
      "--fail", "--silent", "--show-error", "-L",
      "--connect-timeout", as.character(connect_timeout),
      "--max-time", as.character(max_time),
      "--speed-time", as.character(speed_time),
      "--speed-limit", as.character(speed_limit),
      "--ssl-reqd", "--disable-epsv", "--ipv4",
      "--user", "anonymous:",
      "-o", shQuote(dest_tmp), shQuote(url)
    )

    res <- suppressWarnings(system2("curl", args = args, stdout = TRUE, stderr = TRUE))
    status <- attr(res, "status")
    if (is.null(status)) status <- 0L

    ok <- (status == 0L && file.exists(dest_tmp) && file.info(dest_tmp)$size > min_bytes)
    if (ok) {
      if (!file.rename(dest_tmp, dest)) {
        file.copy(dest_tmp, dest, overwrite = TRUE)
        unlink(dest_tmp)
      }
    } else {
      try(unlink(dest_tmp), silent = TRUE)
      detail <- head(grep("^curl: ", res, value = TRUE), 1L)
      if (length(detail)) {
        detail <- gsub("[[:alpha:]][[:alnum:]+.-]*://[^[:space:]]+", "[URL]", detail)
        detail <- gsub(dest_tmp, "[temporary file]", detail, fixed = TRUE)
        detail <- substr(gsub("[[:cntrl:]]", " ", detail), 1L, 240L)
      }
      error <- sprintf("%s (curl exit status %d)", basename(dest), status)
      if (status == 0L) error <- paste0(error, ". Missing or undersized output file")
      if (length(detail)) error <- paste0(error, ". ", detail)
      return(list(ok = FALSE, error = error))
    }
  }

  list(ok = .is_complete_set(out_dir, genomeID, min_bytes = min_bytes))
}

#' Download BV-BRC genomes using a two-pass FTPS strategy
#'
#' Downloads genome file sets in parallel using a short first-pass timeout.
#' Genomes that fail the first pass are retried with a longer timeout before
#' being excluded as real failures. Optional progress reports completed genome
#' attempts rather than individual file transfers.
#'
#' @param genome_ids Character vector of BV-BRC genome IDs.
#' @param out_dir Character. Directory where genome files should be written.
#' @param workers_first Integer. Number of parallel workers used for the first
#'   download pass. Default: `8`.
#' @param workers_second Integer. Number of parallel workers used for retry
#'   downloads. Default: `8`.
#' @param log_file Character or `NULL`. Optional path for FTPS status and
#'   failure logging.
#' @param verbose Logical. Print persistent FTPS status messages.
#'   Default: `TRUE`.
#' @param progress Logical. Show transient genome download counters.
#'   Default: `TRUE`.
#'
#' @param skip_existing Logical. Reuse complete local files. If FALSE, refresh
#'   files on both download passes. Default: TRUE.
#'
#' @return Character vector of genome IDs with complete file sets after both
#'   download passes.
#' @keywords internal
.ftps_download_two_pass <- function(genome_ids, out_dir,
                                    workers_first = 8L,
                                    workers_second = 8L,
                                    log_file = NULL,
                                    verbose = TRUE,
                                    progress = TRUE,
                                    skip_existing = TRUE) {
  genome_ids <- unique(as.character(genome_ids))
  if (!length(genome_ids)) {
    return(character(0))
  }

  if (!is.null(log_file)) {
    dir.create(dirname(log_file), recursive = TRUE, showWarnings = FALSE)
    cat(sprintf("[%s] FTPS run start: %d genomes\n", Sys.time(), length(genome_ids)),
      file = log_file, append = TRUE
    )
  }

  old_plan <- future::plan()
  on.exit(future::plan(old_plan), add = TRUE)

  workers_first <- .resolve_workers(requested = workers_first, n_tasks = length(genome_ids))

  .amr_status(sprintf("FTPS pass 1 (45s timeout; workers=%d)", workers_first),
    verbose = verbose,
    log_path = log_file
  )

  .amr_set_future_plan(workers_first)

  res1 <- .amr_with_progress({
  p <- .amr_progressor(
    steps = length(genome_ids),
    progress = progress,
    label = "Downloading selected genomes",
    message = "Downloading selected genomes"
  )

  p(
    amount = 0,
    message = "Downloading selected genomes"
  )

  furrr::future_map(
    genome_ids,
    function(gid) {
      result <- .ftps_download_one(
        gid, out_dir,
        connect_timeout = 10L, max_time = 45L,
        speed_time = 30L, speed_limit = 2048L,
        skip_existing = skip_existing
      )

      p(
        message = "Downloading selected genomes"
      )

      result
    },
    .options = furrr::furrr_options(seed = TRUE)
  )
}, progress = progress, type = "steps")

  ok1 <- purrr::map_lgl(res1, "ok")
  ok_ids_1 <- genome_ids[ok1]
  fail_ids <- genome_ids[!ok1]

  .amr_status(sprintf("Pass 1: ok=%d, fail=%d", length(ok_ids_1), length(fail_ids)),
    verbose = verbose,
    log_path = log_file
  )
  if (!length(fail_ids)) {
    return(ok_ids_1)
  }

  workers_second <- .resolve_workers(
    requested = workers_second,
    n_tasks = length(fail_ids)
  )

  .amr_status(sprintf("FTPS pass 2 (120s timeout; workers=%d) for failed genomes", workers_second),
    verbose = verbose,
    log_path = log_file
  )

  .amr_set_future_plan(workers_second)

  res2 <- .amr_with_progress({
  p <- .amr_progressor(
    steps = length(fail_ids),
    progress = progress,
    label = "Retrying failed genome downloads",
    message = "Retrying failed genome downloads"
  )

  p(
    amount = 0,
    message = "Retrying failed genome downloads"
  )

  furrr::future_map(
    fail_ids,
    function(gid) {
      result <- .ftps_download_one(
        gid, out_dir,
        connect_timeout = 10L, max_time = 120L,
        speed_time = 30L, speed_limit = 2048L,
        skip_existing = skip_existing
      )

      p(
        message = "Retrying failed genome downloads"
      )

      result
    },
    .options = furrr::furrr_options(seed = TRUE)
  )
}, progress = progress, type = "steps")

  ok2 <- purrr::map_lgl(res2, "ok")
  ok_ids_2 <- fail_ids[ok2]
  still_fail <- setdiff(fail_ids, ok_ids_2)

  .amr_status(sprintf("Pass 2: ok=%d, still_fail=%d", length(ok_ids_2), length(still_fail)),
    verbose = verbose,
    log_path = log_file
  )
  if (!is.null(log_file)) {
    # Prefer an error from the retry pass when any genomes still failed.
    example <- head(unlist(purrr::map(c(res2, res1), "error"), use.names = FALSE), 1L)
    if (length(example)) {
      .amr_status("Example FTPS error for ", example, log_path = log_file)
    }
    if (length(still_fail)) {
      cat("Fail IDs (excluded): ", paste(head(still_fail, 50), collapse = ", "), "\n",
        file = log_file, append = TRUE
      )
    }
  }

  unique(c(ok_ids_1, ok_ids_2))
}

#' Fetch BV-BRC bacterial genome data
#'
#' Run the BV-BRC CLI (`p3-all-genomes`) inside a Docker image and return results as a tibble.
#'
#' @param image Character scalar. Docker image with BV-BRC CLI preinstalled.
#'   Defaults to `"danylmb/bvbrc:5.3"`.
#' @param verbose Logical. If TRUE, prints informative progress messages. Default: TRUE.
#'
#' @return A tibble with bacterial genome metadata (BV-BRC column names intact).
#' @keywords internal
.fetchBVBRCdata <- function(image = "danylmb/bvbrc:5.3", verbose = TRUE,
    container_config = .createContainerConfig()) {

  if (isTRUE(verbose)) {
    message("Please wait. Fetching BV-BRC bacterial genome metadata.")
  }

  raw_data <- .runContainerCommand(container_config, args = c(
    "run", "--rm", image, "p3-all-genomes",
    "--in", "superkingdom,Bacteria", "--eq", "genome_quality,Good",
    "--in", "genome_status,WGS,Complete", "--attr",
    paste0("genome_id,genome_name,genome_quality,genome_status,",
           "taxon_id,species,strain,_version_,",
           "collection_year,state_province,latitude,longitude,",
           "antimicrobial_resistance_evidence,assembly_accession,isolation_country,",
           "isolation_source,disease,host_common_name")
  ), stdout = TRUE, stderr = FALSE)
  if (!is.null(attr(raw_data, "status"))) stop("BV-BRC CLI call failed.", call. = FALSE)
  # If BV-BRC server is down
  if (length(raw_data) == 0L) {
    stop("BV-BRC returned no data. The service may be unavailable.")
  }

  # Parse and coerce to character to avoid numeric interpretation losing trailing 0s
  df <- utils::read.table(
    text = raw_data, sep = "\t", header = TRUE, fill = TRUE,
    quote = "", check.names = FALSE, comment.char = "", colClasses = "character"
  )
  df <- tibble::as_tibble(df) |>
    dplyr::mutate(dplyr::across(dplyr::everything(), ~ iconv(.x, from = "", to = "UTF-8", sub = "")))

  if (isTRUE(verbose)) {
    message(glue::glue("Retrieved {nrow(df)} rows x {ncol(df)} columns."))
  }

  return(df)
}

#' Parse BV-BRC TSV output
#'
#' Safely cleans blank links and weird formatting for a safe merge of the BV-BRC
#' TSV data into a tibble.
#'
#' @param x Character vector of output lines from a BV-BRC CLI command.
#'
#' @return A tibble with minimal name repair.
#' @keywords internal
.parse_bvbrc_tsv <- function(x) {
  if (!length(x)) {
    return(tibble::tibble())
  }

  x <- as.character(x)
  x <- x[nzchar(trimws(x))]

  # Keep only lines that look like TSV records/headers
  x <- x[grepl("\t", x, fixed = TRUE)]

  if (!length(x)) {
    return(tibble::tibble())
  }

  txt <- paste(x, collapse = "\n")
  df <- utils::read.table(
    text = txt,
    sep = "\t",
    header = TRUE,
    fill = TRUE,
    quote = "",
    check.names = FALSE,
    comment.char = "",
    colClasses = "character"
  )

  tibble::as_tibble(df, .name_repair = "minimal")
}


#' Apply QC filters to BV-BRC genome metadata
#'
#' Quality control step with default values for contamination and completeness.
#' Optional filters for other genome stats to find genomes that are X deviations
#' away from the median values for those stats. This shouldn't be applied to
#' jobs that use more than one diverse taxon at a time though! Requires a fairly
#' normal distribution like you'd see for (most) single species
#' Returns the cleaned table, retained genome IDs, and a rejection log.
#'
#' CheckM contamination and completeness are treated as the primary QC gate.
#' Deviation-based filters are optional and are best suited to single-taxon runs.
#'
#' @param genome_tbl A tibble of genome metadata containing BV-BRC genome columns.
#' @param max_checkm_contam Numeric scalar. Maximum allowed CheckM contamination (%).
#' @param min_checkm_complete Numeric scalar. Minimum allowed CheckM completeness (%).
#' @param gc_deviations Optional numeric scalar. Maximum SDs from the median GC content.
#' @param length_deviations Optional numeric scalar. Maximum SDs from the median genome length.
#' @param cds_deviations Optional numeric scalar. Maximum SDs from the median CDS count.
#'
#' @return A list with components:
#' \describe{
#'   \item{qc_tbl}{QC-annotated genome table}
#'   \item{keep_ids}{Character vector of retained genome IDs}
#'   \item{rejections}{Tibble describing dropped genomes and reasons}
#' }
#' @keywords internal
.apply_metadata_qc <- function(genome_tbl,
                               max_checkm_contam = 5,
                               min_checkm_complete = 95,
                               gc_deviations = NULL,
                               length_deviations = NULL,
                               cds_deviations = NULL) {
  numify <- function(x) suppressWarnings(as.numeric(x))

  safe_median <- function(x) {
    x <- x[is.finite(x)]
    if (!length(x)) {
      return(NA_real_)
    }
    stats::median(x)
  }

  safe_sd <- function(x) {
    x <- x[is.finite(x)]
    if (length(x) < 2L) {
      return(NA_real_)
    }
    stats::sd(x)
  }

  qc <- tibble::as_tibble(genome_tbl) |>
    dplyr::mutate(
      genome_length_qc = numify(.data$`genome.genome_length`),
      gc_content_qc = numify(.data$`genome.gc_content`),
      cds_qc = numify(.data$`genome.cds`),
      checkm_completeness_qc = numify(.data$`genome.checkm_completeness`),
      checkm_contamination_qc = numify(.data$`genome.checkm_contamination`)
    )

  med_len <- safe_median(qc$genome_length_qc)
  sd_len <- safe_sd(qc$genome_length_qc)
  med_gc <- safe_median(qc$gc_content_qc)
  sd_gc <- safe_sd(qc$gc_content_qc)
  med_cds <- safe_median(qc$cds_qc)
  sd_cds <- safe_sd(qc$cds_qc)

  z_len <- if (!is.null(length_deviations) && is.finite(sd_len) && sd_len > 0) {
    abs(qc$genome_length_qc - med_len) / sd_len
  } else {
    rep(NA_real_, nrow(qc))
  }

  z_gc <- if (!is.null(gc_deviations) && is.finite(sd_gc) && sd_gc > 0) {
    abs(qc$gc_content_qc - med_gc) / sd_gc
  } else {
    rep(NA_real_, nrow(qc))
  }

  z_cds <- if (!is.null(cds_deviations) && is.finite(sd_cds) && sd_cds > 0) {
    abs(qc$cds_qc - med_cds) / sd_cds
  } else {
    rep(NA_real_, nrow(qc))
  }

  qc <- qc |>
    dplyr::mutate(
      flag_checkm_missing = is.na(.data$checkm_completeness_qc) | is.na(.data$checkm_contamination_qc),
      flag_checkm_contam = !is.na(.data$checkm_contamination_qc) & .data$checkm_contamination_qc > max_checkm_contam,
      flag_checkm_complete = !is.na(.data$checkm_completeness_qc) & .data$checkm_completeness_qc < min_checkm_complete,
      flag_checkm = .data$flag_checkm_missing | .data$flag_checkm_contam | .data$flag_checkm_complete,
      flag_length = if (!is.null(length_deviations) && is.finite(sd_len) && sd_len > 0) {
        !is.na(z_len) & z_len > length_deviations
      } else {
        FALSE
      },
      flag_gc = if (!is.null(gc_deviations) && is.finite(sd_gc) && sd_gc > 0) {
        !is.na(z_gc) & z_gc > gc_deviations
      } else {
        FALSE
      },
      flag_cds = if (!is.null(cds_deviations) && is.finite(sd_cds) && sd_cds > 0) {
        !is.na(z_cds) & z_cds > cds_deviations
      } else {
        FALSE
      },
      qc_keep = !(.data$flag_checkm | .data$flag_length | .data$flag_gc | .data$flag_cds)
    )

  make_rejects <- function(flag, rule, observed, threshold, comparator) {
    idx <- which(flag %in% TRUE)
    if (!length(idx)) {
      return(NULL)
    }
    tibble::tibble(
      genome_id = qc$`genome.genome_id`[idx],
      genome_name = qc$`genome.genome_name`[idx],
      species = qc$`genome.species`[idx],
      failed_rule = rule,
      observed = as.character(observed[idx]),
      threshold = as.character(threshold),
      comparator = comparator,
      action_taken = "dropped"
    )
  }

  reject_list <- list(
    make_rejects(
      qc$flag_checkm_missing,
      "checkm_missing",
      ifelse(qc$flag_checkm_missing, "missing", NA_character_),
      "present",
      "is present"
    ),
    make_rejects(
      qc$flag_checkm_contam,
      "checkm_contamination",
      qc$checkm_contamination_qc,
      max_checkm_contam,
      ">"
    ),
    make_rejects(
      qc$flag_checkm_complete,
      "checkm_completeness",
      qc$checkm_completeness_qc,
      min_checkm_complete,
      "<"
    )
  )

  if (!is.null(gc_deviations)) {
    reject_list[[length(reject_list) + 1L]] <- make_rejects(
      qc$flag_gc,
      "gc_deviation_sd",
      z_gc,
      gc_deviations,
      ">"
    )
  }

  if (!is.null(length_deviations)) {
    reject_list[[length(reject_list) + 1L]] <- make_rejects(
      qc$flag_length,
      "length_deviation_sd",
      z_len,
      length_deviations,
      ">"
    )
  }

  if (!is.null(cds_deviations)) {
    reject_list[[length(reject_list) + 1L]] <- make_rejects(
      qc$flag_cds,
      "cds_deviation_sd",
      z_cds,
      cds_deviations,
      ">"
    )
  }

  rejections <- dplyr::bind_rows(reject_list)
  if (nrow(rejections) == 0L) {
    rejections <- tibble::tibble(
      genome_id = character(),
      genome_name = character(),
      species = character(),
      failed_rule = character(),
      observed = character(),
      threshold = character(),
      comparator = character(),
      action_taken = character()
    )
  }

  list(
    qc_tbl = qc,
    keep_ids = unique(qc$`genome.genome_id`[qc$qc_keep]),
    rejections = rejections
  )
}

# Get rid of genomes that are missing files
.purge_genome_files <- function(genome_path, genome_ids, log_file = NULL) {
  genome_ids <- unique(as.character(genome_ids))
  if (!length(genome_ids)) {
    return(invisible(0L))
  }

  exts <- c(
    ".fna",
    ".PATRIC.faa",
    ".PATRIC.gff",
    ".gto",
    ".orig2id.tsv",
    ".fna.tmp",
    ".PATRIC.faa.tmp",
    ".PATRIC.gff.tmp"
  )

  n_removed <- 0L
  for (gid in genome_ids) {
    paths <- file.path(genome_path, paste0(gid, exts))
    existing <- paths[file.exists(paths)]
    if (length(existing)) {
      unlink(existing, force = TRUE)
      n_removed <- n_removed + length(existing)
    }
  }

  if (!is.null(log_file) && length(genome_ids)) {
    cat(
      sprintf(
        "[%s] Purged incomplete genomes: %s\n",
        Sys.time(), paste(head(genome_ids, 50), collapse = ", ")
      ),
      file = log_file, append = TRUE
    )
  }

  invisible(n_removed)
}

#' Update the cached BV-BRC CLI metadata database
#'
#' Fetches bacterial genome metadata from BV-BRC using the BV-BRC CLI and stores
#' it in a shared BiocFileCache-managed DuckDB database.
#'
#' If the metadata table exists and is older than `max_age_days`, it is refreshed;
#' otherwise, the existing table is loaded. BV-BRC column names are preserved
#' exactly.
#'
#' This cache is used only by the `"cli"` metadata backend. The `"api"` backend
#' queries BV-BRC directly and does not use or need this DuckDB.
#'
#' The cached DuckDB can be removed with
#' `removeLocalDatabases("BV-BRC")`. It will be recreated automatically the next
#' time the CLI metadata backend is used.
#'
#' @param base_dir Character. Project root. Retained for compatibility with the
#'   overall amRdata workflow; the cache itself is managed by BiocFileCache.
#' @param max_age_days Integer. Refresh the table if older than this many days. Default: 30.
#' @param image Character. Docker image used by `.fetchBVBRCdata()`. Default: `"danylmb/bvbrc:5.3"`.
#' @param verbose Logical. If TRUE, prints informative messages. Default: TRUE.
#'
#' @return A tibble containing BV-BRC bacterial genome metadata.
#' @keywords internal
.updateBVBRCdata <- function(base_dir = ".",
                             max_age_days = 30L,
                             image = "danylmb/bvbrc:5.3",
                             verbose = TRUE,
                             container_backend = "auto",
                             container_images = NULL,
                             container_cache = NULL) {
  container_config <- .createContainerConfig(container_backend, container_images, container_cache)

  base_dir <- normalizePath(base_dir, mustWork = FALSE)

  logs_dir <- file.path(base_dir, "data", "logs")
  dir.create(logs_dir, recursive = TRUE, showWarnings = FALSE)

  # Creates the BiocFileCache-assisted home for BV-BRC data
  db_path <- .amr_bfc_bvbrc_path(create = TRUE)
  table_name <- "bvbrc_bac_data"
  meta_table <- "__meta"

  con <- DBI::dbConnect(duckdb::duckdb(), dbdir = db_path)

  DBI::dbExecute(
    con,
    glue::glue("CREATE TABLE IF NOT EXISTS {meta_table} (
                 table_name TEXT PRIMARY KEY,
                 last_updated TIMESTAMP
               )")
  )

  # Tiny update check helper
  .last_updated <- function(con, table_name) {
    res <- tryCatch(
      DBI::dbGetQuery(
        con,
        glue::glue("SELECT last_updated FROM {meta_table}
                    WHERE table_name = {DBI::dbQuoteString(con, table_name)}")
      ),
      error = function(e) NULL
    )
    if (is.null(res) || nrow(res) == 0L) {
      return(NA)
    }
    as.POSIXct(res$last_updated[[1]], origin = "1970-01-01", tz = "UTC")
  }

  tables <- DBI::dbListTables(con)
  needs_refresh <- TRUE

  if (table_name %in% tables) {
    if (isTRUE(verbose)) message("BV-BRC table exists. Checking time since last update.")
    last_up <- .last_updated(con, table_name)

    if (!is.na(last_up)) {
      age_days <- as.numeric(difftime(Sys.time(), last_up, units = "days"))
      needs_refresh <- isTRUE(age_days > max_age_days)
      if (isTRUE(verbose)) message(paste0(round(age_days, 1), " days since last update."))
    } else {
      file_mtime <- tryCatch(file.info(db_path)$mtime, error = function(e) NA)
      if (!is.na(file_mtime)) {
        age_days <- as.numeric(difftime(Sys.time(), file_mtime, units = "days"))
        needs_refresh <- isTRUE(age_days > max_age_days)
        if (isTRUE(verbose)) message(paste0(round(age_days, 1), " days since last update (file mtime)."))
      } else {
        needs_refresh <- TRUE
      }
    }
  } else {
    if (isTRUE(verbose)) message("BV-BRC metadata table does not exist. Creating.")
    needs_refresh <- TRUE
  }

  if (needs_refresh) {
    if (isTRUE(verbose)) message("Fetching fresh BV-BRC metadata.")
    bvbrc_bacs <- .fetchBVBRCdata(image = image, verbose = verbose, container_config = container_config)

    if (isTRUE(verbose)) message("Writing table to DuckDB.")
    DBI::dbWriteTable(con, table_name, bvbrc_bacs, overwrite = TRUE)

    DBI::dbExecute(
      con,
      glue::glue("INSERT OR REPLACE INTO {meta_table} (table_name, last_updated)
                  VALUES ({DBI::dbQuoteString(con, table_name)}, CURRENT_TIMESTAMP)")
    )

    if (isTRUE(verbose)) {
      message(glue::glue("Saved {nrow(bvbrc_bacs)} rows x {ncol(bvbrc_bacs)} columns to {db_path} (table '{table_name}')."))
    }
  } else {
    if (isTRUE(verbose)) message("Table is up-to-date. Loading from DuckDB.")
    bvbrc_bacs <- tibble::as_tibble(DBI::dbReadTable(con, table_name))
    if (isTRUE(verbose)) {
      message(glue::glue("Loaded {nrow(bvbrc_bacs)} rows x {ncol(bvbrc_bacs)} columns from existing table."))
    }
  }

  DBI::dbDisconnect(con)
  invisible(bvbrc_bacs)
}

#' Retrieve BV-BRC records for user-provided bacteria
#'
#' Resolves taxon IDs and species-name substrings against the locally cached
#' BV-BRC bacterial metadata table. Numeric inputs are matched as taxon IDs;
#' other inputs are matched case-insensitively against species names.
#'
#' Individual inputs that cannot be resolved generate warnings. The function
#' returns an empty tibble if none of the supplied inputs can be matched.
#'
#' @param base_dir Character. Project root used by the amRdata workflow.
#'   Default: `"."`.
#' @param user_bacs Character vector of taxon IDs and/or species-name strings.
#' @param verbose Logical. Print persistent query-resolution messages.
#'   Default: `TRUE`.
#'
#' @return A tibble containing matched `genome.taxon_id` and `genome.species`
#'   values.
#' @keywords internal
.retrieveCustomQuery <- function(base_dir = ".",
                                 user_bacs = c("90371", "Bacillus subtilis"),
                                 verbose = TRUE,
                                 container_config = .createContainerConfig()) {
  base_dir <- normalizePath(base_dir, mustWork = FALSE)

  # Ensure global BV-BRC metadata exists/updated at <base_dir>/data/bvbrc/...
  bvbrc_bacs <- .updateBVBRCdata(base_dir = base_dir, verbose = verbose, container_backend = container_config)

  bac_input_data <- tibble::tibble(
    genome.taxon_id = character(),
    genome.species  = character()
  )

  for (user_bac in user_bacs) {
    if (.id_checker(user_bac)) {
      if (isTRUE(verbose)) message("Numeric input detected: ", user_bac)
      if (user_bac %in% bvbrc_bacs$genome.taxon_id) {
        bac_name <- bvbrc_bacs$genome.species[bvbrc_bacs$genome.taxon_id == user_bac]
        bac_df <- tibble::tibble(
          genome.taxon_id = user_bac,
          genome.species  = unique(bac_name)
        )
        bac_input_data <- dplyr::bind_rows(bac_input_data, bac_df)
      } else {
        warning("No match in the database for taxon ID: ", user_bac, call. = FALSE)
      }
    } else {
      if (isTRUE(verbose)) message("String input detected: ", user_bac)
      matched <- stringr::str_detect(
        bvbrc_bacs$genome.species,
        stringr::fixed(user_bac, ignore_case = TRUE)
      )
      if (any(matched, na.rm = TRUE)) {
        matched_indices <- which(matched)
        bac_df <- tibble::tibble(
          genome.taxon_id = bvbrc_bacs$genome.taxon_id[matched_indices],
          genome.species  = bvbrc_bacs$genome.species[matched_indices]
        ) |> dplyr::distinct()
        bac_input_data <- dplyr::bind_rows(bac_input_data, bac_df)
      } else {
        warning("No match in the database for species substring: ", user_bac, call. = FALSE)
      }
    }
  }

  bac_input_data <- bac_input_data[!is.na(bac_input_data$genome.species), ]

  return(bac_input_data)
}




#' Generate a shortened database name from taxon IDs or species names
#'
#' This function creates an identifier by combining abbreviated species names
#' or taxon IDs. For species names, it uses the first letter of the genus and
#' the first two letters of the species. For single-word names, it appends "sp".
#' For numeric taxon IDs, it prefixes them with "tid_".
#'
#' @param user_bacs Character vector containing mixed inputs of taxon IDs
#' and/or species names.
#'
#' Defaults to `c("90371", "Bacillus subtilis")`.
#'
#' @return A single character string representing the combined shortened name.
#'
#' @examples
#' \dontrun{
#' .generateDBname(c("90371", "Bacillus subtilis"))
#' .generateDBname(c("12345", "Escherichia coli", "Lactobacillus"))
#' }
#'
.generateDBname <- function(user_bacs) {
  db_parts <- c()

  for (user_bac in user_bacs) {
    if (.id_checker(user_bac)) {
      db_parts <- c(db_parts, paste0("tid_", user_bac))
    } else {
      parts <- stringr::str_split(user_bac, " ")[[1]]
      if (length(parts) == 1) {
        # If only one word, use "sp" as the second part
        abbreviation <- paste0(stringr::str_sub(parts[1], 1, 1), "sp")
      } else {
        abbreviation <- paste0(stringr::str_sub(parts[1], 1, 1), stringr::str_sub(parts[2], 1, 2))
      }
      db_parts <- c(db_parts, abbreviation)
    }
  }

  db_name <- paste(db_parts, collapse = "_")
  return(db_name)
}

#' Retrieve genome IDs for each taxon via BV-BRC and DuckDB
#'
#' Resolves user-provided taxa to taxon IDs using the local BV-BRC cache, then
#' returns distinct genome IDs (Good + WGS/Complete). Also writes a 'bac_data'
#' table to the per-selection DuckDB with a cache snapshot of core fields.
#'
#' @return A character vector of distinct `genome.genome_id`, or NULL if none found.
.retrieveQueryIDs <- function(base_dir = ".",
                              user_bacs,
                              verbose = TRUE,
                              container_config = .createContainerConfig()) {
  base_dir <- normalizePath(base_dir, mustWork = FALSE)

  if (isTRUE(verbose)) message("Resolving input taxa.")
  bac_input_data <- .retrieveCustomQuery(base_dir = base_dir, user_bacs = user_bacs, verbose = verbose, container_config = container_config)

  if (is.null(bac_input_data) || nrow(bac_input_data) == 0) {
    message("No valid input provided or no matches found.")
    return(NULL)
  }

  # Per-selection DB path
  paths <- .buildDBpath(base_dir = base_dir, user_bacs = user_bacs)
  db_path <- paths$db_path

  # Got a cache? Use that, it's fast
  cache_db <- .amr_bfc_bvbrc_path(create = FALSE)
  if (is.null(cache_db) || !file.exists(cache_db)) {
    stop("BV-BRC cache not found in BiocFileCache. Run .updateBVBRCdata() first.")
  }

  con_cache <- DBI::dbConnect(duckdb::duckdb(), dbdir = cache_db, read_only = TRUE)
  on.exit(try(DBI::dbDisconnect(con_cache), silent = TRUE), add = TRUE)

  taxon_ids <- unique(bac_input_data$genome.taxon_id)
  if (isTRUE(verbose)) message("Querying cache for ", length(taxon_ids), " taxon IDs.")

  taxon_list_sql <- paste(DBI::dbQuoteString(con_cache, taxon_ids), collapse = ", ")
  sql_ids <- sprintf(
    "SELECT DISTINCT
       \"genome.genome_id\"   AS gid,
       \"genome.genome_name\" AS genome_name,
       \"genome.taxon_id\"    AS taxon_id,
       \"genome.species\"     AS species,
       \"genome.strain\"      AS strain
     FROM bvbrc_bac_data
     WHERE \"genome.taxon_id\" IN (%s)
       AND \"genome.genome_quality\" = 'Good'
       AND \"genome.genome_status\"  IN ('WGS','Complete')",
    taxon_list_sql
  )
  cache_rows <- DBI::dbGetQuery(con_cache, sql_ids)
  valid_id_re <- "^[0-9]+\\.[0-9]+$"
  cache_rows <- cache_rows[grepl(valid_id_re, cache_rows$gid), , drop = FALSE]

  if (nrow(cache_rows) == 0L) {
    message("No valid genome IDs found.")
    return(NULL)
  }

  genome_ids <- unique(cache_rows$gid)
  if (isTRUE(verbose)) message("Collected ", length(genome_ids), " distinct genome IDs (cache).")

  # Write 'bac_data' from cache
  con <- DBI::dbConnect(duckdb::duckdb(), dbdir = db_path)
  on.exit(try(DBI::dbDisconnect(con), silent = TRUE), add = TRUE)

  bac_data_tbl <- data.frame(
    `genome.genome_id` = cache_rows$gid,
    `genome.genome_name` = cache_rows$genome_name,
    `genome.taxon_id` = cache_rows$taxon_id,
    `genome.species` = cache_rows$species,
    `genome.strain` = cache_rows$strain,
    stringsAsFactors = FALSE
  )
  DBI::dbWriteTable(con, "bac_data", bac_data_tbl, overwrite = TRUE)
  if (isTRUE(verbose)) message("Wrote table 'bac_data' to: ", db_path)

  genome_ids
}

#' Extract AMR Data Table
#'
#' This function generates and retrieves AMR data for a batch of genome IDs.
#' It uses BV-BRC tools within a Docker container to fetch and process the data based on the input parameters.
#'
#' @param batch_genome_IDs A character vector containing genome IDs to query.
#' @param abx_filter A string specifying the antibiotic filter criteria. This can be in the form
#'   `"--required antibiotic"` or `"--in antibiotic,drug1,drug2"`.
#' @param drug_fields A string specifying the drug fields (attributes) to include in the output.
#'   This corresponds to the attributes retrieved by the `p3-get-genome-drugs` tool.
#' @param image Character. Docker image. Default "danylmb/bvbrc:5.3".
#' @param verbose Logical. If TRUE, prints concise messages.
#'
#' @details
#' The function performs the following steps:
#' 1. Ensures the required Docker image (`danylmb/bvbrc:5.3`) is pulled.
#' 2. Creates a genome ID table using `p3-echo` and writes it to a temporary file.
#' 3. Processes the generated file with the `p3-get-genome-drugs` tool to query the AMR data.
#'
#' @return A character vector with the output data from `p3-get-genome-drugs`, typically in tabular format.
#'
#' @note
#' The BV-BRC Docker image (`danylmb/bvbrc:5.3`) must be installed and available on the system.
#'
#' @examples
#' \dontrun{
#' batch_ids <- c("genome1", "genome2", "genome3")
#' abx_filter <- "--required antibiotic"
#' drug_attrs <- "antibiotic,resistance"
#' temp_path <- "/tmp"
#'
#' result <- .extractAMRtable(batch_ids, abx_filter, drug_attrs, temp_path)
#' print(result)
#' }
#'
#' @keywords internal
.extractAMRtable <- function(base_dir,
                             batch_genome_IDs,
                             abx_filter,
                             drug_fields,
                             image = "danylmb/bvbrc:5.3",
                             verbose = TRUE,
                             container_backend = "auto",
                             container_images = NULL,
                             container_cache = NULL) {
  container_config <- .createContainerConfig(container_backend, container_images, container_cache)

  container_config <- .prepareContainerImages(container_config, image)

  base_dir <- normalizePath(base_dir, mustWork = FALSE)
  data_dir <- file.path(base_dir, "data")
  tmp_dir <- file.path(data_dir, "tmp")
  dir.create(tmp_dir, recursive = TRUE, showWarnings = FALSE)

  if (isTRUE(verbose)) {
    message("Preparing AMR query input for ", length(batch_genome_IDs), " genomes.")
  }


  # Generate genome list with p3-echo
  echo_args <- c(
    "run", "--rm",
    image, "p3-echo",
    "--title=genome_drug.genome_id", batch_genome_IDs
  )
  genome_ids_output <- suppressWarnings(
    .runContainerCommand(container_config, args = echo_args, stdout = TRUE, stderr = TRUE)
  )

  # Write a temporary file in data/tmp/
  tmp_in <- tempfile(tmpdir = tmp_dir, pattern = "genome_drug_ids_", fileext = ".tsv")
  writeLines(genome_ids_output, con = tmp_in)
  tmp_in_mounted <- file.path("/data", "tmp", basename(tmp_in))

  # Allow abx_filter to be a single string with spaces OR a vector of args
  abx_args <-
    if (length(abx_filter) == 1L) {
      strsplit(abx_filter, "[[:space:]]+", perl = TRUE)[[1]]
    } else {
      abx_filter
    }

  # Query drug data
  drug_args <- c(
    "run", "--rm",
    "-v", paste0(data_dir, ":/data"),
    image, "p3-get-genome-drugs",
    "--input", tmp_in_mounted,
    abx_args,
    "--attr", drug_fields
  )

  if (isTRUE(verbose)) {
    message("Running AMR query.")
  }
  drug_data <- suppressWarnings(.runContainerCommand(container_config, args = drug_args, stdout = TRUE, stderr = TRUE))

  # Clean up after yourself
  try(unlink(tmp_in), silent = TRUE)

  return(drug_data)
}

#' This function retrieves metadata for the given genome IDs.
#'
#' @param base_dir Character. Project root.
#' @param batch_genome_IDs Vector of genome IDs.
#' @param filter_type Character. Either "AMR" or "microTraits" (sets data fields).
#' @param amr_fields Character. Attributes (comma-separated) for AMR metadata.
#' @param microtrait_fields Character. Attributes for microtraits.
#' @param image Character.
#' @param verbose Logical.
#'
#' @return A character vector containing the retrieved genome data.
#'
.extractGenomeData <- function(base_dir,
                               batch_genome_IDs,
                               filter_type,
                               amr_fields,
                               microtrait_fields,
                               image = "danylmb/bvbrc:5.3",
                               verbose = TRUE,
                               container_config = .createContainerConfig()) {
  container_config <- .prepareContainerImages(container_config, image)

  base_dir <- normalizePath(base_dir, mustWork = FALSE)
  data_dir <- file.path(base_dir, "data")
  tmp_dir <- file.path(data_dir, "tmp")
  dir.create(tmp_dir, recursive = TRUE, showWarnings = FALSE)

  if (isTRUE(verbose)) {
    message("Preparing genome metadata input for ", length(batch_genome_IDs), " genomes.")
  }


  # Generate genome list with p3-echo
  echo_args <- c(
    "run", "--rm",
    image, "p3-echo",
    "--title=genome.genome_id", batch_genome_IDs
  )
  genome_ids_output <- suppressWarnings(
    .runContainerCommand(container_config, args = echo_args, stdout = TRUE, stderr = TRUE)
  )

  tmp_in <- tempfile(tmpdir = tmp_dir, pattern = "genome_ids_", fileext = ".tsv")
  writeLines(genome_ids_output, con = tmp_in)
  tmp_in_mounted <- file.path("/data", "tmp", basename(tmp_in))

  # Choose attributes (AMR for this workflow)
  chosen_fields <- if (identical(filter_type, "AMR")) amr_fields else microtrait_fields

  get_args <- c(
    "run", "--rm",
    "-v", paste0(data_dir, ":/data"),
    image, "p3-get-genome-data",
    "--input", tmp_in_mounted,
    "--attr", chosen_fields
  )

  if (isTRUE(verbose)) {
    message("Running genome metadata query.")
  }
  genome_data <- suppressWarnings(.runContainerCommand(container_config, args = get_args, stdout = TRUE, stderr = TRUE))

  # Cleaning up
  try(unlink(tmp_in), silent = TRUE)

  return(genome_data)
}

#' Retrieve AMR or Microtrait metadata from BV-BRC and store in DuckDB
#'
#' Queries BV-BRC for AMR or microtrait metadata for genomes corresponding to user inputs.
#' Results are written to a per-selection DuckDB at:
#'   <base_dir>/data/<bug_dir>/<abbrev>.duckdb
#' Tables written:
#'   - amr_phenotype
#'   - genome_data
#'   - metadata (join on genome IDs returned by BV-BRC)
#'
#' @param user_bacs Character vector. Mixed taxon IDs and/or species strings.
#'   Also used for naming the per-selection DuckDB. How entries are resolved to
#'   genome IDs depends on `metadata_method` -- see Details.
#' @param genome_id_file Character or NULL. Optional path to a file listing genome
#'   IDs (one per line). If provided, genome IDs are read from this file instead of
#'   being resolved from `user_bacs`; blank lines and surrounding whitespace are
#'   ignored. `user_bacs` is still required for naming the per-selection DuckDB.
#'   Default NULL.
#' @param filter_type Character. "AMR" or "microTraits". Default "AMR".
#' @param base_dir Character. Project root. Default ".".
#' @param abx Character or vector. Antibiotic filter. "All" for all antibiotics, else names.
#' @param metadata_method Character. Download backend: `"api"` (default) or
#'   `"cli"` (Dockerized `BV-BRC p3-* CLI`).
#' @param num_workers Integer. Maximum number of parallel workers used for
#'   metadata retrieval, for both the API and CLI backends. Automatically
#'   capped to available CPUs and the number of metadata batches. Default: 8.
#' @param image Character. Docker image. Default "danylmb/bvbrc:5.3".
#' @param max_checkm_contam Numeric scalar. Maximum allowed CheckM contamination (%).
#' @param min_checkm_complete Numeric scalar. Minimum allowed CheckM completeness (%).
#' @param gc_deviations Optional numeric scalar. Maximum SDs from the median GC content.
#' @param length_deviations Optional numeric scalar. Maximum SDs from the median genome length.
#' @param cds_deviations Optional numeric scalar. Maximum SDs from the median CDS count.
#' @param debug Logical. If TRUE, retain `metadata_full` and QC columns for inspection.
#' @param verbose Logical. If TRUE, print progress messages.
#'
#' @details
#' `metadata_method` selects how `user_bacs` entries are resolved to genome IDs,
#' and the two backends do not use identical matching rules. For the same input
#' they can return different genome sets:
#'
#' \itemize{
#'   \item \strong{Species strings.} `"cli"` does a case-insensitive substring
#'     match against `genome.species` (so `"Escherichia"` matches
#'     `"Escherichia coli"`). `"api"` does an exact match on the `species` field;
#'     a string that does not match any species exactly resolves to zero genomes
#'     and emits a warning.
#'   \item \strong{Numeric taxon IDs.} `"cli"` matches only genomes whose own
#'     `taxon_id` equals the input exactly. `"api"` matches the ID anywhere in
#'     the genome's taxonomic lineage (`taxon_lineage_ids`), so a genus- or
#'     family-rank ID pulls every genome beneath it, and a species-rank ID also
#'     catches strain-level genomes that `"cli"` would miss.
#' }
#'
#' The `"api"` rules are generally the more complete of the two. If you need the
#' two backends to agree, pass an exact species name and a species- or
#' strain-rank taxon ID, or supply `genome_id_file` directly.
#'
#' @return A list with:
#'   - duckdb_path: path to the created DuckDB
#'   - table_name: "metadata"
#' @inheritParams prepareGenomes
#' @export
retrieveMetadata <- function(user_bacs,
                             genome_id_file = NULL,
                             filter_type = "AMR",
                             base_dir = ".",
                             abx = "All",
                             metadata_method = c("api", "cli"),
                             num_workers = 8L,
                             image = "danylmb/bvbrc:5.3",
                             max_checkm_contam = 5,
                             min_checkm_complete = 95,
                             gc_deviations = NULL,
                             length_deviations = NULL,
                             cds_deviations = NULL,
                             debug = FALSE,
                             export_tables = FALSE,
                             load_tables = FALSE,
                             verbose = TRUE,
                             container_backend = "auto",
                             container_images = NULL,
                             container_cache = NULL) {
  container_config <- .createContainerConfig(container_backend, container_images, container_cache)

  base_dir <- normalizePath(base_dir, mustWork = FALSE)
  metadata_method <- match.arg(metadata_method)
  if (metadata_method == "cli") container_config <- .prepareContainerImages(container_config, image)

  if (!is.null(genome_id_file)) {
    if (!file.exists(genome_id_file)) {
      stop("Provided genome_id_file does not exist.")
    }
    if (isTRUE(verbose)) {
      message("Using genome IDs from file: ", genome_id_file)
    }
    genome_ids <- readLines(genome_id_file, warn = FALSE)
    genome_ids <- trimws(genome_ids)
    genome_ids <- genome_ids[genome_ids != ""]
  } else if (identical(metadata_method, "api")) {
    if (isTRUE(verbose)) message("Resolving genome IDs via BV-BRC API.")
    genome_ids <- .resolveGenomeIDsApi(
      base_dir = base_dir,
      user_bacs = user_bacs,
      num_workers = num_workers,
      verbose = verbose
    )
  } else {
    if (isTRUE(verbose)) message("Resolving genome IDs for user inputs.")
    genome_ids <- .retrieveQueryIDs(
      base_dir = base_dir,
      user_bacs = user_bacs,
      verbose = verbose,
      container_config = container_config
    )
  }

  genome_ids <- unique(as.character(genome_ids))
  if (length(genome_ids) == 0L) {
  if (isTRUE(verbose)) {
    message(
      "No genome IDs available for the specified inputs."
    )
  }

  return(NULL)
}

  drug_fields <- paste0(
    "antibiotic,computational_method,",
    "evidence,genome_name,id,",
    "laboratory_typing_method,",
    "laboratory_typing_platform,",
    "measurement,measurement_sign,",
    "measurement_unit,measurement_value,",
    "pmid,resistant_phenotype,",
    "source,taxon_id,testing_standard"
  )

  abx_filter <- if (identical(abx, "All")) {
    "--required antibiotic"
  } else {
    paste0("--in antibiotic,", paste(abx, collapse = ","))
  }

  amr_fields <- paste0(
    "assembly_accession,assembly_method,",
    "bioproject_accession,biosample_accession,",
    "body_sample_site,",
    "body_sample_subsite,collection_date,",
    "collection_year,disease,",
    "genbank_accessions,genome_name,",
    "genome_quality,genome_status,",
    "geographic_location,geographic_group,host_age,",
    "host_common_name,host_gender,host_group,",
    "host_health,isolation_country,",
    "isolation_site,isolation_source,",
    "ncbi_project_id,phenotype,publication,",
    "refseq_accessions,",
    "refseq_project_id,sra_accession,species,taxon_id"
  )

  microtrait_fields <- paste0(
    amr_fields, ",genome_length,gram_stain,",
    "habitat,",
    "host_name,",
    "host_scientific_name,",
    "isolation_comments,",
    "lab_host,",
    "latitude,",
    "optimal_temperature,",
    "other_environmental,",
    "oxygen_requirement,",
    "rrna,",
    "salinity,",
    "sporulation,",
    "temperature_range,",
    "trna"
  )

  qc_fields <- c(
    "genome_length",
    "gc_content",
    "contigs",
    "cds",
    "rrna",
    "trna",
    "checkm_completeness",
    "checkm_contamination"
  )

  amr_fields <- paste(
    unique(c(strsplit(amr_fields, ",", fixed = TRUE)[[1]], qc_fields)),
    collapse = ","
  )
  microtrait_fields <- paste(
    unique(c(strsplit(microtrait_fields, ",", fixed = TRUE)[[1]], qc_fields)),
    collapse = ","
  )

  batch_size <- 500L
  genome_batches <- split(genome_ids, ceiling(seq_along(genome_ids) / batch_size))

  if (identical(metadata_method, "api")) {
    # BV-BRC Data API path (Docker-free, resilient; see R/bvbrc_api.R, issue #30)
    # Don't need to build a future pool for this branch either
    if (isTRUE(verbose)) message("Retrieving AMR phenotype data via BV-BRC API.")
    combined_drug_data_tbl <- .extractAMRtableApi(
      genome_ids = genome_ids, abx = abx, num_workers = num_workers, verbose = verbose)

    if (isTRUE(verbose)) message("Retrieving genome metadata via BV-BRC API.")
    gfields <- if (identical(filter_type, "AMR")) amr_fields else microtrait_fields
    combined_genome_data_tbl <- .extractGenomeDataApi(
      genome_ids = genome_ids, fields = gfields, num_workers = num_workers, verbose = verbose
)
  } else {
    n_workers <- .resolve_workers(
      requested = num_workers,
      n_tasks = length(genome_batches)
    )

    old_plan <- future::plan()
    on.exit(future::plan(old_plan), add = TRUE)

    .amr_set_future_plan(n_workers)
    if (isTRUE(verbose)) message("Retrieving AMR phenotype data in batches.")
    batch_drug_data <- furrr::future_map(
      genome_batches,
      function(batch) {
        raw <- .extractAMRtable(
          base_dir = base_dir,
          batch_genome_IDs = batch,
          abx_filter = abx_filter,
          drug_fields = drug_fields,
          image = image,
          verbose = FALSE,
          container_backend = container_config
        )
        .parse_bvbrc_tsv(raw)
      },
      .options = furrr::furrr_options(seed = TRUE)
    )
    combined_drug_data_tbl <- dplyr::bind_rows(batch_drug_data)

    if (isTRUE(verbose)) message("Retrieving genome metadata in batches.")
    batch_genome_data <- furrr::future_map(
      genome_batches,
      function(batch) {
        raw <- .extractGenomeData(
          base_dir = base_dir,
          batch_genome_IDs = batch,
          filter_type = filter_type,
          amr_fields = amr_fields,
          microtrait_fields = microtrait_fields,
          image = image,
          verbose = FALSE,
          container_config = container_config
        )
        .parse_bvbrc_tsv(raw)
      },
      .options = furrr::furrr_options(seed = TRUE)
    )
    combined_genome_data_tbl <- dplyr::bind_rows(batch_genome_data)
  }

  # Normalize to UTF-8 for both methods (parity with the Docker parser).
  combined_drug_data_tbl <- combined_drug_data_tbl |>
    dplyr::mutate(dplyr::across(dplyr::everything(), ~ iconv(.x, from = "", to = "UTF-8", sub = "")))
  if (nrow(combined_drug_data_tbl) == 0L) {
    message("No drug data returned.")
    return(NULL)
  }

  combined_genome_data_tbl <- combined_genome_data_tbl |>
    dplyr::mutate(dplyr::across(dplyr::everything(), ~ iconv(.x, from = "", to = "UTF-8", sub = "")))
  if (nrow(combined_genome_data_tbl) == 0L) {
    message("No genome data returned.")
    return(NULL)
  }

  if ("genome.genome_id" %in% names(combined_genome_data_tbl)) {
    combined_genome_data_tbl <- combined_genome_data_tbl |>
      dplyr::filter(grepl("^[0-9]+\\.[0-9]+$", .data$`genome.genome_id`)) |>
      dplyr::distinct(`genome.genome_id`, .keep_all = TRUE)
  }

  if ("genome_drug.genome_id" %in% names(combined_drug_data_tbl)) {
    combined_drug_data_tbl <- combined_drug_data_tbl |>
      dplyr::filter(grepl("^[0-9]+\\.[0-9]+$", .data$`genome_drug.genome_id`))
  }

  qc_out <- .apply_metadata_qc(
    genome_tbl = combined_genome_data_tbl,
    max_checkm_contam = max_checkm_contam,
    min_checkm_complete = min_checkm_complete,
    gc_deviations = gc_deviations,
    length_deviations = length_deviations,
    cds_deviations = cds_deviations
  )

  keep_ids <- qc_out$keep_ids
  if (!length(keep_ids)) {
    message("No genomes passed QC.")
    return(NULL)
  }

  combined_genome_data_tbl <- combined_genome_data_tbl |>
    dplyr::filter(`genome.genome_id` %in% keep_ids)

  combined_drug_data_tbl <- combined_drug_data_tbl |>
    dplyr::filter(`genome_drug.genome_id` %in% keep_ids)

  paths <- .buildDBpath(base_dir = base_dir, user_bacs = user_bacs)
  db_path <- paths$db_path
  logs_dir <- file.path(base_dir, "data", "logs")
  dir.create(logs_dir, recursive = TRUE, showWarnings = FALSE)

  cat(sprintf("[%s] Writing metadata DuckDB: %s\n", Sys.time(), db_path),
    file = file.path(logs_dir, "bvbrc.log"), append = TRUE
  )

  con <- DBI::dbConnect(duckdb::duckdb(), dbdir = db_path)
  on.exit(try(DBI::dbDisconnect(con), silent = TRUE), add = TRUE)

  DBI::dbWriteTable(con, "amr_phenotype", combined_drug_data_tbl, overwrite = TRUE)
  DBI::dbWriteTable(con, "genome_data", combined_genome_data_tbl, overwrite = TRUE)
  DBI::dbWriteTable(con, "metadata_qc", qc_out$qc_tbl, overwrite = TRUE)
  DBI::dbWriteTable(con, "metadata_qc_rejections", qc_out$rejections, overwrite = TRUE)

  if (isTRUE(verbose)) message("Joining AMR phenotype and genome metadata.")
  DBI::dbExecute(con, '
    CREATE OR REPLACE TABLE metadata_full AS
    SELECT *
    FROM amr_phenotype
    INNER JOIN genome_data
      ON amr_phenotype."genome_drug.genome_id" = genome_data."genome.genome_id"
  ')

  qc_drop_cols <- c(
    "genome.genome_length",
    "genome.gc_content",
    "genome.contigs",
    "genome.cds",
    "genome.rrna",
    "genome.trna",
    "genome.checkm_completeness",
    "genome.checkm_contamination"
  )

  if (isTRUE(debug)) {
    DBI::dbExecute(con, "CREATE OR REPLACE TABLE metadata AS SELECT * FROM metadata_full")
  } else {
    keep_cols <- setdiff(DBI::dbListFields(con, "metadata_full"), qc_drop_cols)
    select_sql <- paste(DBI::dbQuoteIdentifier(con, keep_cols), collapse = ", ")
    DBI::dbExecute(
      con,
      paste0("CREATE OR REPLACE TABLE metadata AS SELECT ", select_sql, " FROM metadata_full")
    )
    DBI::dbExecute(con, "DROP TABLE metadata_full")
  }

  n_targets <- length(genome_ids)
  n_amr_ids <- DBI::dbGetQuery(con, '
    SELECT COUNT(DISTINCT "genome_drug.genome_id") AS n FROM amr_phenotype
  ')$n
  n_gmeta_ids <- DBI::dbGetQuery(con, '
    SELECT COUNT(DISTINCT "genome.genome_id") AS n FROM genome_data
  ')$n

  if (isTRUE(verbose)) {
    message(
      "Initial summary: targets=", n_targets,
      " | AMR genomes=", n_amr_ids,
      " | genome_data genomes=", n_gmeta_ids
    )
    message(
      "QC summary: kept=", length(keep_ids),
      " | dropped=", nrow(qc_out$rejections)
    )
  }

  .create_amr_tagged_view(con)

  n_bac <- if ("bac_data" %in% DBI::dbListTables(con)) {
    DBI::dbGetQuery(con, '
      SELECT COUNT(DISTINCT "genome.genome_id") AS n FROM bac_data
    ')$n
  } else {
    NA_integer_
  }

  n_amr_ids <- DBI::dbGetQuery(con, '
    SELECT COUNT(DISTINCT "genome_drug.genome_id") AS n FROM amr_phenotype
  ')$n
  n_gmeta_ids <- DBI::dbGetQuery(con, '
    SELECT COUNT(DISTINCT "genome.genome_id") AS n FROM genome_data
  ')$n

  ids_zero_amr <- DBI::dbGetQuery(
    con,
    '
    WITH sel AS (SELECT DISTINCT "genome.genome_id" AS gid FROM genome_data),
         got AS (SELECT DISTINCT "genome_drug.genome_id" AS gid FROM amr_phenotype)
    SELECT sel.gid
    FROM sel LEFT JOIN got USING (gid)
    WHERE got.gid IS NULL
    ORDER BY sel.gid
    '
  )$gid

  if (isTRUE(verbose)) {
    message("Final summary:")
    message("  targets      : ", length(genome_ids))
    message("  bac_data     : ", n_bac)
    message("  genome_data  : ", n_gmeta_ids)
    message("  amr_phenotype: ", n_amr_ids)
    message("  genomes with 0 AMR rows: ", length(ids_zero_amr))
    if (length(ids_zero_amr)) {
      message("  e.g.: ", paste(utils::head(ids_zero_amr, 10), collapse = ", "))
    }
  }

  export_res <- NULL
  if (isTRUE(export_tables) || isTRUE(load_tables)) {
    export_res <- exportTables(
      paths$db_path,
      export_tables = export_tables,
      load_tables = load_tables,
      verbose = verbose
    )
  }

  if (isTRUE(load_tables)) {
    return(list(
      duckdb_path = db_path,
      table_name = "metadata",
      data = if (!is.null(export_res)) export_res$data else NULL
    ))
  }

  list(duckdb_path = db_path, table_name = "metadata")
}

#' Filter genomes by AMR phenotype and metadata, and store results in DuckDB
#'
#' Preferred path: use per-selection DB "metadata" table (from retrieveMetadata()) and
#' apply evidence & genome_quality filters.
#'
#' Fallback path: if "metadata" is missing and fallback_to_bvbrc_cache = TRUE,
#' read BV-BRC cache at default BiocFileCache data directory, derive genome IDs
#' from user_bacs (taxon IDs or species substring), and write a minimal
#' "filtered" table (without AMR evidence filtering).
#'
#' @param evidence_mode Character. One of:
#'   "lab_only"   (default) -> only laboratory evidence
#'   "lab_or_comp"          -> laboratory OR computational evidence; if the
#'                             evidence column is NA/blank, a laboratory typing
#'                             method or computational method must be present
#'   "comp_only"            -> only computational evidence
#'   "any"                  -> no AMR required (from genome_data; Good only)
#' @return A path to a DuckDB database and table_name = "filtered"
.filterGenomes <- function(user_bacs,
                           base_dir = ".",
                           evidence_mode = c("lab_only", "lab_or_comp", "comp_only", "any"),
                           verbose = TRUE,
                           fallback_to_bvbrc_cache = FALSE) {
  evidence_mode <- match.arg(evidence_mode)
  base_dir <- normalizePath(base_dir, mustWork = FALSE)
  paths <- .buildDBpath(base_dir = base_dir, user_bacs = user_bacs)
  db_path <- paths$db_path

  con <- DBI::dbConnect(duckdb::duckdb(), dbdir = db_path)
  on.exit(try(DBI::dbDisconnect(con), silent = TRUE), add = TRUE)

  # The convenient "Metadata Exists" path
  if ("metadata" %in% DBI::dbListTables(con)) {
    if (isTRUE(verbose)) message("Loading metadata for filtering.")

    # If "any", AMR data not needed, just fetch qualifying genome_data
    if (evidence_mode == "any") {
      gd <- DBI::dbReadTable(con, "genome_data")
      if (is.null(gd) || nrow(gd) == 0) {
        stop("No data available in 'genome_data'.")
      }
      gd <- tibble::as_tibble(gd) |>
        dplyr::filter(`genome.genome_quality` == "Good") |>
        dplyr::distinct(`genome.genome_id`)
      # Keep BV-BRC column name
      DBI::dbWriteTable(con, "filtered", gd, overwrite = TRUE)
      if (isTRUE(verbose)) {
        message("Post-filter distinct genomes (any): ", nrow(gd))
        message("Wrote table 'filtered' to: ", db_path)
      }
      return(list(duckdb_path = db_path, table_name = "filtered"))
    }

    # Otherwise, open up the metadata and start interrogating the AMR data
    md <- DBI::dbReadTable(con, "metadata")
    if (is.null(md) || nrow(md) == 0) {
      message("No data available in 'metadata'.")
      return(NULL)
    }

    md <- .amr_filter_evidence(tibble::as_tibble(md), evidence_mode)

    md <- md |>
      dplyr::filter(`genome.genome_quality` == "Good") |>
      dplyr::filter(`genome_drug.resistant_phenotype` %in% c("Resistant", "Susceptible", "Intermediate")) |>
      dplyr::distinct(`genome.genome_id`) # keep BV-BRC column name

    DBI::dbWriteTable(con, "filtered", md, overwrite = TRUE)
    if (isTRUE(verbose)) {
      message("Post-filter distinct genomes: ", nrow(md))
      message("Wrote table 'filtered' to: ", db_path)
    }
    return(list(duckdb_path = db_path, table_name = "filtered"))
  }

  # No metadata fallback
  if (!isTRUE(fallback_to_bvbrc_cache)) {
    stop("No 'metadata' table found in ", db_path, ". Run retrieveMetadata() first.")
  }
  if (isTRUE(verbose)) {
    message("No 'metadata' in per-selection DB. Falling back to BV-BRC cache in BiocFileCache.")
  }

  cache_db <- .amr_bfc_bvbrc_path(create = FALSE)
  if (is.null(cache_db) || !file.exists(cache_db)) {
    stop("BV-BRC cache not found in BiocFileCache. Run .updateBVBRCdata() first.")
  }

  con_cache <- DBI::dbConnect(duckdb::duckdb(), dbdir = cache_db, read_only = TRUE)
  on.exit(try(DBI::dbDisconnect(con_cache), silent = TRUE), add = TRUE)

  if (!"bvbrc_bac_data" %in% DBI::dbListTables(con_cache)) {
    stop("Table 'bvbrc_bac_data' not found in BV-BRC cache: ", cache_db)
  }

  bv <- tibble::as_tibble(DBI::dbReadTable(con_cache, "bvbrc_bac_data"))
  sel <- tibble::tibble(`genome.genome_id` = character())

  for (v in user_bacs) {
    if (.id_checker(v)) {
      v_chr <- as.character(v)
      matches <- bv[bv$`genome.taxon_id` == v_chr, , drop = FALSE]
    } else {
      matches <- bv[stringr::str_detect(
        bv$`genome.species`,
        stringr::fixed(v, ignore_case = TRUE)
      ), , drop = FALSE]
    }
    if (nrow(matches)) {
      sel <- dplyr::bind_rows(
        sel,
        tibble::tibble(`genome.genome_id` = as.character(matches$`genome.genome_id`))
      )
    }
  }
  sel <- dplyr::distinct(sel)

  if (nrow(sel) == 0L) {
    stop("No genomes matched user_bacs in BV-BRC cache.")
  }

  DBI::dbWriteTable(con, "filtered", sel, overwrite = TRUE)
  if (isTRUE(verbose)) message("Wrote table 'filtered' to: ", db_path)

  list(duckdb_path = db_path, table_name = "filtered")
}

#' Helps check if a complete set exists after DL (.fna + .PATRIC.faa + .PATRIC.gff)
#' @keywords internal
.is_complete_set <- function(dir, genomeID, min_bytes = 100) {
  fna <- file.path(dir, paste0(genomeID, ".fna"))
  faa <- file.path(dir, paste0(genomeID, ".PATRIC.faa"))
  gff <- file.path(dir, paste0(genomeID, ".PATRIC.gff"))
  paths <- c(fna, faa, gff)
  all(file.exists(paths)) &&
    all(purrr::map_dbl(paths, function(x) file.info(x)$size) > min_bytes)
}

#' Helps collate completed genomes into a set
#' @keywords internal
.list_complete <- function(dir, genome_ids, min_bytes = 100) {
  genome_ids[purrr::map_lgl(genome_ids, .is_complete_set, dir = dir, min_bytes = min_bytes)]
}

### BV-BRC CLI downloader [slower by comparison, but does not need FTP server]
#' Using p3-dump-genomes in CLI to fetch FASTA and .gto files
#' @keywords internal
.cli_dump_fastas_gto_chunk <- function(image, out_dir, genome_ids, tag, tries = 3L,
    container_config = .createContainerConfig()) {
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
  out_dir <- normalizePath(out_dir, mustWork = TRUE)
  .isDownloadComplete <- function(gid) {
    files <- file.path(out_dir, paste0(gid, c(".fna", ".PATRIC.faa", ".gto")))
    all(file.exists(files)) && all(file.info(files)$size > 100)
  }
  genome_ids <- genome_ids[!vapply(genome_ids, .isDownloadComplete, logical(1))]
  if (!length(genome_ids)) return(TRUE)
  container_config <- .prepareContainerImages(container_config, image)
  ids_file <- file.path(out_dir, paste0("ids_", tag, ".txt"))
  writeLines(genome_ids, ids_file)
  log_file <- file.path(out_dir, paste0("download_chunk_", tag, ".log"))
  shell <- .pick_shell(image, container_config = container_config)
  mount <- .docker_path(out_dir)

  # IDs are written without a header. Tell the CLI explicitly so the first
  # genome of every chunk is not silently discarded as a column heading.
  sh_cmd <- paste0(
    if (shell == "bash") "set -o pipefail; " else "",
    'tr -d "\\r" < /out/', basename(ids_file),
    ' | p3-dump-genomes --nohead --col 1 --outDir /out --fasta --prot --gto -'
  )
  args <- c("run", "--rm", "-v", paste0(mount, ":/out"), image, shell, "-lc", sh_cmd)
  res <- suppressWarnings(.runContainerCommand(container_config, args = args, stdout = TRUE, stderr = TRUE))
  .log_tool_output(log_file, "BV-BRC download", res)
  st <- attr(res, "status")
  if (is.null(st)) st <- 0L

  for (gid in genome_ids) {
    for (suffix in c(".fa", ".fasta")) {
      source <- file.path(out_dir, paste0(gid, suffix))
      if (file.exists(source)) file.rename(source, file.path(out_dir, paste0(gid, ".fna")))
    }
    faa <- file.path(out_dir, paste0(gid, ".faa"))
    if (file.exists(faa)) file.rename(faa, file.path(out_dir, paste0(gid, ".PATRIC.faa")))
    fna <- file.path(out_dir, paste0(gid, ".fna"))
    if (file.exists(fna)) .strip_fasta_preamble(fna)
  }
  missing <- genome_ids[!vapply(genome_ids, .isDownloadComplete, logical(1))]
  if (st != 0L || length(missing)) {
    if (tries > 1L) {
      Sys.sleep(1)
      return(.cli_dump_fastas_gto_chunk(image, out_dir,
        if (length(missing)) missing else genome_ids, tag, tries - 1L,
        container_config = container_config))
    }
    stop("BV-BRC download failed for chunk ", tag, " (exit status ", st,
         "). Missing/incomplete genomes: ", paste(missing, collapse = ", "),
         ". See ", log_file, call. = FALSE)
  }
  TRUE
}


#' Exports GFF files from the downloaded GTO per genome in each chunk
#' @keywords internal
.cli_export_gff_chunk <- function(image, out_dir, genome_ids, tag, tries = 3L,
    container_config = .createContainerConfig()) {
  container_config <- .prepareContainerImages(container_config, image)

  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
  out_dir <- normalizePath(out_dir, mustWork = TRUE)
  ids_file <- file.path(out_dir, paste0("ids_", tag, ".txt"))
  writeLines(genome_ids, ids_file)

  exporter <- "/usr/bin/rast-export-genome"
  log_file <- file.path(out_dir, paste0("gff_chunk_", tag, ".log"))
  shell <- .pick_shell(image, container_config = container_config)
  mount <- .docker_path(out_dir)
  stderr_file <- file.path(out_dir, paste0("gff_chunk_", tag, ".stderr.txt"))

  # GFFs from BV-BRC .gto export are not directly compatible in Panaroo
  # This block reformats the contig IDs and ensures .gff/.fna pairs work together
  sh_cmd <- paste0(
    if (shell == "bash") "set -euo pipefail; " else "set -eu; ",
    "fail_n=0; : > /out/", basename(stderr_file), "; ",
    'while IFS= read -r b || [ -n "$b" ]; do ',
    '  b=${b%$\'\\r\'}; [ -n "$b" ] || continue; ',
    '  gto="/out/${b}.gto"; gff="/out/${b}.PATRIC.gff"; map="/out/${b}.orig2id.tsv"; ',
    '  if [ ! -s "$gto" ]; then echo "MISSING_GTO $b" >>/out/', basename(stderr_file), "; fail_n=$((fail_n+1)); continue; fi; ",

    # Export GFF
    '  [ -s "$gff" ] || ', exporter, ' -i "$gto" -o "$gff" gff ',
    '     || { echo "EXPORT_FAIL_GFF $b" >>/out/', basename(stderr_file), "; fail_n=$((fail_n+1)); continue; }; ",

    # Build mapping original_id -> id, and default to id if original_id missing
    "  if command -v jq >/dev/null 2>&1; then ",
    '    jq -r \'.contigs[] | [(.original_id // .id), .id] | @tsv\' "$gto" > "$map"; ',
    "  else ",
    '    python3 - "$gto" > "$map" <<\'PY\'\n',
    "import sys, json\n",
    "g = json.load(open(sys.argv[1]))\n",
    'for c in g.get("contigs", []):\n',
    '    o = c.get("original_id") or c.get("id")\n',
    '    i = c.get("id")\n',
    "    if o and i:\n",
    '        print(f"{o}\\t{i}")\n',
    "PY\n",
    "  fi; ",

  # Relabel GFF sequence IDs: original_id -> id
  "  awk 'FNR==NR{m[$1]=$2; next} ",
  "       /^##sequence-region/ { key=$2; sub(/^accn\\|/, \"\", key); if (key in m) {$2=m[key]} print; next } ",
  "       /^#/ { print; next } ",
  '       { key=$1; sub(/^accn\\|/, "", key); if (key in m) $1=m[key]; print }\' "$map" "$gff" > "${gff}.tmp" && mv "${gff}.tmp" "$gff"; ',
  "done < /out/", basename(ids_file), "; ",
  '[ "$fail_n" -eq 0 ]'
  )

  args <- c("run", "--rm", "-v", paste0(mount, ":/out"), image, shell, "-lc", sh_cmd)
  res <- suppressWarnings(.runContainerCommand(container_config, args = args, stdout = TRUE, stderr = TRUE))
  .log_tool_output(log_file, "BV-BRC GFF export", res)
  st <- attr(res, "status")
  if (is.null(st)) st <- 0L

  missing <- genome_ids[!vapply(genome_ids, function(gid) {
    file <- file.path(out_dir, paste0(gid, ".PATRIC.gff"))
    file.exists(file) && file.info(file)$size > 0
  }, logical(1))]
  if (st != 0L || length(missing)) {
    if (tries > 1L) {
      Sys.sleep(1)
      return(.cli_export_gff_chunk(image, out_dir, genome_ids, tag, tries - 1L,
        container_config = container_config))
    }
    stop("BV-BRC GFF export failed for chunk ", tag, " (exit status ", st,
         "). Missing/empty GFFs: ", paste(missing, collapse = ", "),
         ". See ", log_file, " and ", stderr_file, call. = FALSE)
  }

  # Apply sanitizer for GFFs after they've been extracted
  for (gid in genome_ids) {
    gff <- file.path(out_dir, paste0(gid, ".PATRIC.gff"))
    if (file.exists(gff)) .sanitize_gff(gff)
  }

  TRUE
}

#' Download .fna, .faa, .gff files for filtered BV-BRC genomes
#'
#' Default and fast method="ftp"
#'
#' Alternative path to bypass FTP: method="cli"
#'
#' @param base_dir Project root (results layout preserved).
#' @param user_bacs Input label(s) used to locate per-selection DB path.
#' @param metadata_method "api" (default) or "cli". Filters genomes for download.
#' @param method "ftp" (default) or "cli". Genome data downloader.
#' @param image Docker image for CLI path (default "danylmb/bvbrc:5.3").
#' @param skip_existing Logical; if TRUE, do not re-download genomes already complete. Default TRUE.
#' @param ftp_workers Parallel workers for FTP path (default 8).
#' @param cli_fasta_workers Parallel chunk containers for FASTA+GTO (default 8).
#' @param cli_gff_workers Parallel chunk containers for GFF export (default 8).
#' @param chunk_size Genomes per chunk container (default 10).
#' @param evidence_mode Character. Which AMR evidence is acceptable when building
#'   the download set: `"lab_only"` (default), `"lab_or_comp"`, `"comp_only"`, or `"any"`.
#' @param verbose Logical. Print persistent status messages during genome
#'   retrieval. Default: `TRUE`.
#' @param progress Logical. Show temporary progress for parallel genome or
#'   chunk retrieval. Default: `TRUE`.
#' @return Character vector of genome IDs with complete file sets on disk.
#' @inheritParams prepareGenomes
#' @export
retrieveGenomes <- function(base_dir = ".",
                            user_bacs,
                            metadata_method = c("api", "cli"),
                            method = c("ftp", "cli"),
                            image = "danylmb/bvbrc:5.3",
                            skip_existing = TRUE,
                            ftp_workers = 8L,
                            cli_fasta_workers = 8L,
                            cli_gff_workers = 8L,
                            chunk_size = 10L,
                            evidence_mode = c("lab_only", "lab_or_comp", "comp_only", "any"),
                            verbose = TRUE,
                            progress = TRUE,
                            container_backend = "auto",
                            container_images = NULL,
                            container_cache = NULL) {
  container_config <- .createContainerConfig(container_backend, container_images, container_cache)

  metadata_method = match.arg(metadata_method)
  method <- match.arg(method)
  evidence_mode <- match.arg(evidence_mode)
  base_dir <- normalizePath(base_dir, mustWork = FALSE)

  # Use 'filtered' if already prepared, or start filtering
  if (isTRUE(verbose))
    message("Preparing download set (checking for existing 'filtered' table).")
  paths <- .amr_dataset_paths(base_dir = base_dir, user_bacs = user_bacs)

  db_path <- paths$working_duckdb

  con <- DBI::dbConnect(duckdb::duckdb(), dbdir = db_path)
  has_filtered <- "filtered" %in% DBI::dbListTables(con)

  DBI::dbDisconnect(con)
  rm(con)

  if (has_filtered) {
    if (isTRUE(verbose)) {
      message("Found existing 'filtered' table.")
    }
  } else {
    if (isTRUE(verbose)) {message(
      "No 'filtered' table found; building metadata with metadata_method = \"",
      metadata_method, "\"."
    )
      }

    meta_out <- retrieveMetadata(
      user_bacs = user_bacs,
      base_dir = base_dir,
      metadata_method = metadata_method,
      image = image,
      verbose = verbose,
      container_backend = container_config
    )

    if (is.null(meta_out)) {
      if (isTRUE(verbose)) {
        message("No genomes available after metadata retrieval. Re-check your input.")
      }
      return(character(0))
    }

    f_out <- .filterGenomes(
      base_dir = base_dir,
      user_bacs = user_bacs,
      evidence_mode = evidence_mode,
      verbose = verbose,
      fallback_to_bvbrc_cache = FALSE
    )

    if (is.null(f_out)) {
      return(character(0))
    }
  }

    con <- DBI::dbConnect(duckdb::duckdb(), dbdir = db_path, read_only = TRUE)

    filtered <- DBI::dbReadTable(con, "filtered")

    DBI::dbDisconnect(con)
    rm(con)

  # What genomes need to be downloaded? Build set as `all_ids`
  all_ids <- tibble::as_tibble(filtered) |>
    dplyr::distinct(`genome.genome_id`) |>
    dplyr::pull(`genome.genome_id`)

  # This looks goofy but we're doing a diff check momentarily, bear with me
  ids <- all_ids

  # Setting updated paths
  genome_path <- paths$genomes
  dir.create(genome_path, recursive = TRUE, showWarnings = FALSE)

  ftp_log <- file.path(paths$genomes, "download.log")

  # Checks what is already  downloaded vs. the full list needed; takes diff
  if (isTRUE(skip_existing)) {
    already <- .list_complete(genome_path, all_ids)
    if (isTRUE(verbose))
      message(length(already), " genomes already completed; skipping.")
    ids <- setdiff(all_ids, already)
  }

  # Is diff length 0? If so, all genomes ready to go, or we filtered them all out!
    if (length(ids) == 0L) {
      if (!length(all_ids)) {
        if (isTRUE(verbose))
          message("No genomes are available for download after filtering.")
        return(character(0))
      }

    if (isTRUE(verbose))
      message("Download of all selected genomes already complete.")

    return(.list_complete(genome_path, all_ids))
  }

  if (identical(method, "ftp")) {
    if (isTRUE(verbose))
      message("Trying FTPS download. Workers=", ftp_workers)

    ok_ids <- .ftps_download_two_pass(
      genome_ids = ids,
      out_dir = genome_path,
      workers_first = ftp_workers,
      workers_second = ftp_workers,
      log_file = ftp_log,
      verbose = verbose,
      progress = progress,
      skip_existing = skip_existing
    )

    dropped_ids <- setdiff(ids, ok_ids)
    if (length(dropped_ids)) {
      .purge_genome_files(
        genome_path = genome_path,
        genome_ids = dropped_ids,
        log_file = NULL
      )
    }

    .amr_status(
      sprintf("FTPS genome summary: attempted=%d, successful=%d, failed=%d",
        length(ids), length(ok_ids), length(dropped_ids)
      ),
      verbose = verbose || length(dropped_ids) > 0L,
      log_path = ftp_log
    )
    if (length(dropped_ids)) message("FTPS diagnostics are in ", ftp_log)

    return(.list_complete(genome_path, all_ids))
  }

  container_config <- .prepareContainerImages(container_config, image)

  # CLI for FASTA, FAA, and GTO, then GFF from GTO
  chunks <- split(ids, ceiling(seq_along(ids) / chunk_size))

  if (isTRUE(verbose)) {
    message("CLI being run in parallel for ",
            length(chunks),
            " data chunks.")
  }

  run_chunk_phase <- function(vecs, tags, workers, fun, message) {
  workers <- .resolve_workers(requested = workers, n_tasks = length(vecs))

  old_plan <- future::plan()
  on.exit(future::plan(old_plan), add = TRUE)

  .amr_set_future_plan(workers)

  .amr_with_progress({
    p <- .amr_progressor(
      steps = length(vecs),
      progress = progress,
      message = message
    )

    p(
      amount = 0,
      message = message
    )

    furrr::future_map2(
      vecs,
      tags,
      function(vec, tag) {
        result <- fun(vec, tag)
        p(message = message)
        result
      },
      .options = furrr::furrr_options(seed = TRUE)
    )
  }, progress = progress, type = "steps")
}

  fa_res <- run_chunk_phase(
      vecs = chunks,
      tags = paste0("fa", seq_along(chunks)),
      workers = cli_fasta_workers,
      fun = function(vec, tag)
        .cli_dump_fastas_gto_chunk(image, genome_path, vec, tag, container_config = container_config),
      message = "Downloading genome chunks"
    )
  fa_ok <- purrr::map_lgl(fa_res, identity)
  if (!all(fa_ok))
    warning(sum(!fa_ok), " data chunks failed.")

  if (isTRUE(verbose)) {
    message("GFF extraction being run in parallel for ",
            length(chunks),
            " data chunks.")
  }

  g_res <- run_chunk_phase(
      vecs = chunks,
      tags = paste0("gff", seq_along(chunks)),
      workers = cli_gff_workers,
      fun = function(vec, tag)
        .cli_export_gff_chunk(image, genome_path, vec, tag, container_config = container_config),
      message = "Extracting GFF chunks"
    )
  g_ok <- purrr::map_lgl(g_res, identity)
  if (!all(g_ok))
    warning(sum(!g_ok), " GFF chunks had failures.")

  # Success set: .fna + .PATRIC.faa + .PATRIC.gff all present per isolate
  ok_ids <- ids[purrr::map_lgl(ids, .is_complete_set, dir = genome_path)]
  if (isTRUE(verbose)) {
    message("Complete file sets downloaded for ",
            length(ok_ids),
            " genomes.")
  }
  .list_complete(genome_path, all_ids)
}

#' Build a table of local genome file paths and write to DuckDB
#'
#' Scans <base_dir>/data/<bug_dir>/genomes for *.PATRIC.gff, *.fna, *.PATRIC.faa,
#' verifies size > 100 bytes, assembles rows per genome, and writes to the per-bug
#' DuckDB table "files". This writes a Panaroo input file at:
#'   <base_dir>/data/<bug_dir>/<abbrev>.txt
#'
#' @param base_dir Character. Project root.
#' @param user_bacs Character vector. Used to locate per-bug directories and DB.
#' @param verbose Logical. If TRUE, prints messages.
#'
#' @return A path to a DuckDB database and table_name = "files".
genomeList <- function(base_dir = ".",
                       user_bacs,
                       expected_ids = NULL,
                       verbose = TRUE) {
  base_dir <- normalizePath(base_dir, mustWork = FALSE)

  paths <- .amr_dataset_paths(base_dir = base_dir, user_bacs = user_bacs)
  db_path <- paths$working_duckdb
  genome_path <- paths$genomes

  files_all <- sort(list.files(genome_path, full.names = TRUE))
  files_all <- files_all[file.info(files_all)$size > 100]

  # Separate by type
  gff_files <- files_all[grepl("\\.PATRIC\\.gff$", files_all)]
  fna_files <- files_all[grepl("\\.fna$", files_all)]
  faa_files <- files_all[grepl("\\.PATRIC\\.faa$", files_all)]

  purrr::walk(
  fna_files,
  .strip_fasta_preamble
)

  gff_ids <- sub("\\.PATRIC\\.gff$", "", basename(gff_files))
  fna_ids <- sub("\\.fna$", "", basename(fna_files))
  faa_ids <- sub("\\.PATRIC\\.faa$", "", basename(faa_files))

  genome_ids <- unique(c(gff_ids, fna_ids, faa_ids))

  # Make sure all the files we want are present
  if (!is.null(expected_ids)) {
    genome_ids <- intersect(genome_ids, unique(as.character(expected_ids)))
  }

  list_of_files <- purrr::map(genome_ids, function(genomeID) {
    gff_path <- file.path(genome_path, paste0(genomeID, ".PATRIC.gff"))
    fna_path <- file.path(genome_path, paste0(genomeID, ".fna"))
    faa_path <- file.path(genome_path, paste0(genomeID, ".PATRIC.faa"))

    data.frame(
      genome_id = genomeID,
      gff_path = if (file.exists(gff_path) && file.info(gff_path)$size > 100) gff_path else NA,
      fna_path = if (file.exists(fna_path) && file.info(fna_path)$size > 100) fna_path else NA,
      faa_path = if (file.exists(faa_path) && file.info(faa_path)$size > 100) faa_path else NA,
      panaroo_input = if (
        file.exists(gff_path) && file.exists(fna_path) && file.exists(faa_path) &&
          file.info(gff_path)$size > 100 && file.info(fna_path)$size > 100 && file.info(faa_path)$size > 100
      ) {
        paste(gff_path, fna_path)
      } else {
        NA
      },
      stringsAsFactors = FALSE
    )
  }) |> purrr::list_rbind()
  list_of_files <- tibble::as_tibble(list_of_files) |>
    dplyr::filter(!is.na(panaroo_input))

  con <- DBI::dbConnect(duckdb::duckdb(), dbdir = db_path)
  on.exit(try(DBI::dbDisconnect(con), silent = TRUE), add = TRUE)
  DBI::dbWriteTable(con, "files", list_of_files, overwrite = TRUE)

  # Write Panaroo input next to the DB
  panaroo_txt <- paths$panaroo_input
  writeLines(na.omit(list_of_files$panaroo_input), con = panaroo_txt)

  .amr_status(
    "Genome file index ready.",
    verbose = verbose
  )

  list(duckdb_path = db_path, table_name = "files")
}


#' Download and prepare all files for a chosen bacterial species or TaxID
#'
#' This wrapper takes `user_bacs` input (species names and/or taxon IDs),
#' retrieves the corresponding filtered genome set from BV-BRC, downloads all
#' required genome files (.fna, .PATRIC.faa, .PATRIC.gff), and produces the
#' Panaroo input table via `genomeList()`. These outputs are used for the
#' data_processing.R script next.
#'
#' Internally, this runs:
#'   1. `retrieveGenomes()`  – filters BV-BRC metadata, selects genomes, downloads files.
#'   2. `genomeList()`       – scans downloaded files and writes a "files" table
#'                             in the per-selection DuckDB.
#'
#' The per-selection DuckDB is located automatically under:
#'   <base_dir>/data/<bug_dir>/<abbrev>.duckdb
#'
#' @param user_bacs Character vector. Species and/or taxon IDs (e.g.
#'   `c("Shigella sonnei", "624")`).
#' @param genome_id_file Character or NULL. Optional path to a file listing genome
#'   IDs (one per line), passed through to `retrieveMetadata()`. If provided, the
#'   metadata step is restricted to these genome IDs instead of resolving them from
#'   `user_bacs`. Default NULL.
#' @param base_dir Character. Project root directory. Default `"."`.
#' @param method Character. Genome download method passed to `retrieveGenomes()`.
#'   `"ftp"` (default) or `"cli"`.
#' @param metadata_method Character. Metadata download method passed to `retrieveMetadata()`.
#'   `"api"` (default) or `"cli"`.
#' @param overwrite Logical. Passed to metadata filtering and DuckDB creation.
#'   Default FALSE.
#' @param evidence_mode Character. Sets what types of AMR evidence is acceptable.
#'    Default `lab_only`. `any` will not require AMR data for downloads. This will
#'    return very large download lists for many species!
#' @param num_workers Integer. Parallel workers used for metadata and genome download.
#'    Applied to both FTP and CLI download branches. Default: 8.
#' @param chunk_size Integer. Size of each genome dataset chunk per download thread.
#' @param image Character. Docker image used by the CLI metadata and download
#'   paths, passed to `retrieveMetadata()` and `retrieveGenomes()`.
#'   Default `"danylmb/bvbrc:5.3"`.
#' @param max_checkm_contam Numeric scalar. Maximum allowed CheckM contamination (%).
#' @param min_checkm_complete Numeric scalar. Minimum allowed CheckM completeness (%).
#' @param gc_deviations Optional numeric scalar. Maximum SDs from the median GC content.
#' @param length_deviations Optional numeric scalar. Maximum SDs from the median genome length.
#' @param cds_deviations Optional numeric scalar. Maximum SDs from the median CDS count.
#' @param export_tables Logical. If TRUE, export the per-selection DuckDB tables
#'   via `exportTables()` after genome curation. Default FALSE.
#' @param load_tables Logical. If TRUE, also load the exported tables into R and
#'   return them in `data`. Default FALSE.
#' @param debug Logical. If TRUE, keep QC columns in metadata tables.
#' @param verbose Logical. Print persistent console status messages. Default FALSE.
#' @param progress Logical. If `TRUE`, show transient progress updates for
#'   long-running steps without permanently printing them to the console when
#'   the `progressr` package is available. Set to `FALSE` to disable progress
#'   updates. Defaults to `TRUE`, unless overridden by the `amRdata.progress`
#'   option.
#'
#' @return A list (the output of `genomeList()`), containing:
#'   - `duckdb_path`  Path to the per-bug DuckDB
#'   - `table_name`        `"files"`
#'
#' @param container_backend Container runtime: `"auto"`, `"docker"`,
#'   `"apptainer"`, or `"singularity"`. Automatic selection prompts when both
#'   Docker and Apptainer/Singularity are available; batch jobs must choose explicitly.
#' @param container_images Optional named character vector of image overrides.
#'   Names may be `bvbrc`, `panaroo`, `cdhit`, `hmmer`, or exact image references.
#'   Apptainer/Singularity also accept local `.sif` paths.
#' @param container_cache Directory for persistent, reusable SIF images.
#' @export
prepareGenomes <- function(user_bacs,
                           genome_id_file = NULL,
                           base_dir = ".",
                           method = c("ftp", "cli"),
                           metadata_method = c("api", "cli"),
                           overwrite = FALSE,
                           num_workers = 8L,
                           chunk_size = 10L,
                           image = "danylmb/bvbrc:5.3",
                           evidence_mode = c("lab_only", "lab_or_comp", "comp_only", "any"),
                           max_checkm_contam = 5,
                           min_checkm_complete = 95,
                           gc_deviations = NULL,
                           length_deviations = NULL,
                           cds_deviations = NULL,
                           export_tables = FALSE,
                           load_tables = FALSE,
                           debug = FALSE,
                           verbose = FALSE,
                           progress = getOption("amRdata.progress", TRUE),
                           container_backend = "auto",
                           container_images = NULL,
                           container_cache = NULL) {
  container_config <- .createContainerConfig(container_backend, container_images, container_cache)

  method <- match.arg(method)
  metadata_method <- match.arg(metadata_method)
  evidence_mode <- match.arg(evidence_mode)
  if (method == "cli" || metadata_method == "cli") {
    container_config <- .prepareContainerImages(container_config, image)
  }
  base_dir <- normalizePath(base_dir, mustWork = FALSE)

  .amr_status(
    "Downloading data...",
    verbose = verbose
  )

  paths <- .amr_dataset_paths(base_dir = base_dir, user_bacs = user_bacs)
  dir.create(paths$work, recursive = TRUE, showWarnings = FALSE)
  dir.create(paths$genomes, recursive = TRUE, showWarnings = FALSE)
  dir.create(paths$orb, recursive = TRUE, showWarnings = FALSE)
  manifest_path <- file.path(paths$orb, paste0("manifest_", .manifest_run_id(), ".json"))

  manifest <- .manifest_start(
    manifest_path = manifest_path,
    dataset_id = .generateDBname(user_bacs),
    duckdb_path = normalizePath(paths$working_duckdb, mustWork = FALSE),
    base_dir = base_dir,
    selection = list(
      user_bacs = as.character(user_bacs),
      genome_id_file = if (is.null(genome_id_file)) {
        NULL
      } else {
        normalizePath(genome_id_file, mustWork = FALSE)
      }
    ),
    hash_files = FALSE
  )

  container_config$log_dir <- file.path(paths$orb, "container-logs",
    manifest$manifest$runs[[manifest$run_index]]$run_id)

  manifest <- .manifest_event(
    manifest,
    message = "Started genome curation run.",
    details = list(
      method = method,
      metadata_method = metadata_method,
      evidence_mode = evidence_mode,
      overwrite = overwrite
    )
  )

  run_failed <- TRUE
  on.exit(
    if (run_failed) {
      .manifest_finish(
        manifest,
        status = "failed",
        error = "prepareGenomes() exited before successful completion."
      )
    },
    add = TRUE
  )

  # The Docker/p3-all-genomes cache only backs the "cli" method; the "api"
  # method queries BV-BRC directly and has no cache-age concept. Record the
  # stage either way so the manifest never has a silent gap here.
  if (identical(metadata_method, "cli")) {
    manifest <- .manifest_stage(
      manifest,
      name = "prepare_bvbrc_cache",
      status = "success",
      parameters = list(
        max_age_days = 30L
      ),
      outputs = .amr_bfc_bvbrc_path(create = TRUE),
      tool = list(
        name = "BV-BRC",
        interface = "p3-all-genomes"
      ),
      container_config = container_config
    )

  } else {
    manifest <- .manifest_stage(
      manifest,
      name = "prepare_bvbrc_cache",
      status = "skipped",
      message = "metadata_method = \"api\" queries BV-BRC directly; no Docker cache to prepare.",
      tool = list(
        name = "BV-BRC",
        interface = "Data API"
      ),
      container_config = container_config
    )
  }


  manifest <- .manifest_stage(
    manifest,
    name = "retrieve_metadata",
    status = "running",
    parameters = list(
      filter_type = "AMR",
      abx = "All",
      metadata_method = metadata_method,
      max_checkm_contam = max_checkm_contam,
      min_checkm_complete = min_checkm_complete,
      gc_deviations = gc_deviations,
      length_deviations = length_deviations,
      cds_deviations = cds_deviations,
      debug = debug
    ),
    inputs = if (!is.null(genome_id_file)) genome_id_file else character(),
    tool = list(
      name = "BV-BRC",
      docker_image = image
    ),
    container_config = container_config
  )

  meta_out <- .amr_progress_step(
  "Retrieving BV-BRC metadata",
  retrieveMetadata(
    user_bacs = user_bacs,
    genome_id_file = genome_id_file,
    filter_type = "AMR",
    base_dir = base_dir,
    abx = "All",
    metadata_method = metadata_method,
    num_workers = num_workers,
    image = image,
    max_checkm_contam = max_checkm_contam,
    min_checkm_complete = min_checkm_complete,
    gc_deviations = gc_deviations,
    length_deviations = length_deviations,
    cds_deviations = cds_deviations,
    debug = debug,
    verbose = verbose,
    container_backend = container_config
  ),
  progress = progress,
  verbose = verbose
)

if (is.null(meta_out)) {
  return(
    invisible(NULL)
  )
}

  manifest <- .manifest_stage(
    manifest,
    name = "retrieve_metadata",
    status = "success",
    parameters = list(
      filter_type = "AMR",
      abx = "All",
      max_checkm_contam = max_checkm_contam,
      min_checkm_complete = min_checkm_complete,
      gc_deviations = gc_deviations,
      length_deviations = length_deviations,
      cds_deviations = cds_deviations,
      debug = debug
    ),
    outputs = normalizePath(paths$working_duckdb, mustWork = FALSE),
    tool = if (identical(metadata_method, "api")) {
      list(name = "BV-BRC", interface = "Data API")
      } else {
        list(name = "BV-BRC", interface = "BV-BRC CLI", docker_image = image)
      },
      container_config = container_config
  )

  f_out <- .amr_progress_step(
    "Filtering genomes",
    .filterGenomes(
      base_dir = base_dir,
      user_bacs = user_bacs,
      evidence_mode = evidence_mode,
      verbose = verbose,
      fallback_to_bvbrc_cache = FALSE
    ),
    progress = progress,
    verbose = verbose
  )

  if (is.null(f_out)) {
    message("No genomes available after evidence filtering.")
    return(NULL)
  }

  counts <- local({con <- DBI::dbConnect(duckdb::duckdb(), dbdir = paths$working_duckdb, read_only = TRUE)
  on.exit(try(DBI::dbDisconnect(con), silent = TRUE), add = TRUE)

  list(
    n_filtered = DBI::dbGetQuery(con,'SELECT COUNT(DISTINCT "genome.genome_id") AS n FROM filtered')$n,
    n_meta = if ("genome_data" %in% DBI::dbListTables(con)) {DBI::dbGetQuery(con, 'SELECT COUNT(DISTINCT "genome.genome_id") AS n FROM genome_data')$n
      } else {
        NA
      },
      n_amr = if ("amr_phenotype" %in% DBI::dbListTables(con)) {DBI::dbGetQuery(con, 'SELECT COUNT(DISTINCT "genome_drug.genome_id") AS n FROM amr_phenotype')$n
      } else {
        NA
      }
    )
  })

  n_filtered <- counts$n_filtered
  n_meta <- counts$n_meta
  n_amr <- counts$n_amr

  if (isTRUE(verbose)) {
    message(sprintf(
      paste0(
        "Evidence filter summary: isolates with genome data=%s | ",
        "isolates with AMR metadata=%s\n",
        "Remaining genomes with AMR metadata after filtering=%d"
      ),
      ifelse(is.na(n_meta), "NA", n_meta),
      ifelse(is.na(n_amr), "NA", n_amr),
      n_filtered
    ))
  }

  ids <- retrieveGenomes(
  base_dir = base_dir,
  user_bacs = user_bacs,
  metadata_method = metadata_method,
  method = method,
  image = image,
  skip_existing = !overwrite,
  ftp_workers = num_workers,
  cli_fasta_workers = num_workers,
  cli_gff_workers = num_workers,
  chunk_size = chunk_size,
  evidence_mode = evidence_mode,
  verbose = verbose,
  progress = progress,
  container_backend = container_config
)
  if (length(ids) == 0L) {
    message("No genomes downloaded.")
    return(NULL)
  }

  manifest <- .manifest_stage(
    manifest,
    name = "download_genomes",
    status = "success",
    parameters = list(
      method = method,
      workers = num_workers,
      evidence_mode = evidence_mode,
      overwrite = overwrite
    ),
    tool = if (method == "cli") list(name = "BV-BRC", docker_image = image) else list(name = "FTP"),
    outputs = paths$genomes,
    metrics = list(
      genomes_downloaded = length(ids)
    ),
    container_config = container_config
  )

  out <- .amr_progress_step(
    "Indexing genome files",
    genomeList(
      base_dir = base_dir,
      user_bacs = user_bacs,
      expected_ids = ids,
      verbose = verbose
    ),
    progress = progress,
    verbose = verbose
  )

  manifest <- .manifest_stage(
    manifest,
    name = "build_genome_file_table",
    status = "success",
    outputs = c(paths$working_duckdb, paths$panaroo_input),
    metrics = list(
      genomes = length(ids)
    ),
    container_config = container_config
  )

  .amr_status("Data ready.", verbose = verbose)
  .amr_status("Continue with downstream processing using:", verbose = verbose)
  .amr_status("runDataProcessing()", verbose = verbose)

  export_res <- NULL
  if (isTRUE(export_tables) || isTRUE(load_tables)) {
    export_res <- exportTables(
      paths$working_duckdb,
      export_tables = export_tables,
      load_tables = load_tables,
      verbose = verbose
    )
  }

  result <- if (isTRUE(load_tables)) {
    list(
      duckdb_path = paths$working_duckdb,
      table_name = "files",
      data = if (!is.null(export_res)) export_res$data else NULL
    )
  } else {
    out
  }

  manifest <- .manifest_finish(
    manifest,
    status = "success"
  )

  # Prints regardless of verbosity since it's the job actually completing successfully
  message("Genome preparation complete.")

  run_failed <- FALSE

  tryCatch(
    {
      .amr_bfc_register_local(
        path = manifest$path,
        rname = .amr_bfc_manifest_rname(manifest)
      )
    },
    error = function(e) {
      warning(
        "Dataset completed successfully, but its manifest could not be registered ",
        "with BiocFileCache: ",
        conditionMessage(e),
        call. = FALSE
      )
    }
  )

  invisible(result)
}

#' Export DuckDB tables and optionally load them into R
#'
#' Writes selected DuckDB tables to CSV files and optionally returns them as
#' in-memory R data frames.
#'
#' @param duckdb_path Character. Path to the DuckDB file.
#' @param output_dir Character or NULL. Directory for exports. Defaults to
#'   file.path(dirname(duckdb_path), "exports").
#' @param tables Character vector or NULL. Tables to export. If NULL, exports
#'   all tables in the database.
#' @param skip_tables Character vector of table names to exclude.
#' @param include_summary Logical. If TRUE, writes summary.csv and summary.txt.
#' @param load_tables Logical. If TRUE, also return the exported tables as
#'   in-memory R data frames.
#' @param verbose Logical. If TRUE, prints progress messages.
#'
#' @return Invisibly returns a list with exported file paths and, if requested,
#'   in-memory tables.
#' @export
exportTables <- function(duckdb_path,
                         output_dir = NULL,
                         tables = NULL,
                         skip_tables = NULL,
                         include_summary = TRUE,
                         export_formats = c("csv"),
                         export_tables = TRUE,
                         load_tables = FALSE,
                         verbose = TRUE) {
  duckdb_path <- normalizePath(duckdb_path, mustWork = TRUE)

  paths <- .amr_paths_from_duckdb(duckdb_path)

  if (is.null(output_dir)) {
    output_dir <- paths$exports
  }
  output_dir <- normalizePath(output_dir, mustWork = FALSE)
  dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

  export_formats <- unique(tolower(export_formats))
  export_formats[export_formats == "excel"] <- "xlsx"

  allowed_formats <- c("csv", "tsv", "xlsx", "parquet")
  unknown_formats <- setdiff(export_formats, allowed_formats)
  if (length(unknown_formats)) {
    stop("Unsupported export format(s): ", paste(unknown_formats, collapse = ", "))
  }

  if (isTRUE(export_tables) && !length(export_formats)) {
    stop("At least one export format must be supplied when export_tables = TRUE.")
  }

  warn_text_exports <- any(export_formats %in% c("csv", "tsv", "xlsx"))
  if (isTRUE(export_tables) && warn_text_exports) {
    message(
      "\nNote: CSV, TSV, and Excel exports are intended primarily for human readability.\n",
      "However, BV-BRC genome accession are differentiated by trailing zero values.\n",
      "Example: 1282.2280 is a different genome than 1282.228\n",
      "If reading these files into software like Excel, or even re-reading them into R,\n",
      "accession IDs can be read as 'numeric' and trailing zeroes dropped!\n",
      "For programmatic reuse, we suggest using Parquet format, or \n",
      "explicitly import accession ID columns as 'character', not 'numeric'.\n"
    )
  }

  if ("xlsx" %in% export_formats && !requireNamespace("writexl", quietly = TRUE)) {
    stop("Format 'xlsx' was requested but package 'writexl' is not available.")
  }

  con <- DBI::dbConnect(duckdb::duckdb(), dbdir = duckdb_path)
  on.exit(try(DBI::dbDisconnect(con), silent = TRUE), add = TRUE)

  available_tables <- DBI::dbListTables(con)
  if (!length(available_tables)) {
    stop("No tables found in DuckDB: ", duckdb_path)
  }

  default_tables <- c(
    "bac_data",
    "filtered",
    "metadata",
    "genome_data",
    "amr_phenotype",
    "metadata_qc",
    "metadata_qc_rejections",
    "files"
  )

  selected_tables <- if (is.null(tables)) {
    intersect(default_tables, available_tables)
  } else {
    intersect(unique(as.character(tables)), available_tables)
  }

  if (!is.null(skip_tables) && length(skip_tables)) {
    selected_tables <- setdiff(selected_tables, skip_tables)
  }

  if (!length(selected_tables)) {
    stop("No tables left to export after applying skip_tables.")
  }

  preserve_id_text <- .preserve_export_id_text

  write_one <- function(df, stem, fmt) {
    df <- preserve_id_text(df)
    out_file <- file.path(output_dir, paste0(stem, ".", fmt))

    if (fmt == "csv") {
      utils::write.table(
        df,
        file = out_file,
        sep = ",",
        row.names = FALSE,
        col.names = TRUE,
        quote = TRUE,
        na = "",
        qmethod = "double",
        fileEncoding = "UTF-8"
      )
    } else if (fmt == "tsv") {
      utils::write.table(
        df,
        file = out_file,
        sep = "\t",
        row.names = FALSE,
        col.names = TRUE,
        quote = TRUE,
        na = "",
        qmethod = "double",
        fileEncoding = "UTF-8"
      )
    } else if (fmt == "xlsx") {
      writexl::write_xlsx(list(data = df), out_file)
    } else if (fmt == "parquet") {
      arrow::write_parquet(df, out_file)
    } else {
      stop("Unhandled format: ", fmt)
    }

    out_file
  }

  exported_files <- list()
  loaded_tables <- list()

  for (tbl in selected_tables) {
    df <- tibble::as_tibble(DBI::dbReadTable(con, tbl))

    if (isTRUE(export_tables)) {
      for (fmt in export_formats) {
        out_file <- write_one(df, tbl, fmt)
        exported_files[[paste(tbl, fmt, sep = ".")]] <- out_file
      }
      if (isTRUE(verbose)) {
        message("Exported table: ", tbl, " -> ", paste(export_formats, collapse = ", "))
      }
    }

    if (isTRUE(load_tables)) {
      loaded_tables[[tbl]] <- preserve_id_text(df)
    }
  }

  count_if_present <- function(tbl) {
    if (tbl %in% available_tables) {
      as.character(DBI::dbGetQuery(
        con,
        paste0("SELECT COUNT(*) AS n FROM ", DBI::dbQuoteIdentifier(con, tbl))
      )$n[[1]])
    } else {
      NA_character_
    }
  }

  summary_tables <- available_tables
  summary_tbl <- tibble::tibble(
    metric = c(
      "duckdb_path",
      "export_dir",
      "export_formats",
      "tables_requested",
      "tables_exported",
      "table_names",
      paste0(summary_tables, "_rows")
    ),
    value = c(
      duckdb_path,
      output_dir,
      paste(export_formats, collapse = ", "),
      if (is.null(tables)) "default" else paste(unique(as.character(tables)), collapse = ", "),
      as.character(length(exported_files)),
      paste(summary_tables, collapse = ", "),
      purrr::map_chr(summary_tables, count_if_present)
    )
  )

  if (isTRUE(export_tables) && isTRUE(include_summary)) {
    utils::write.table(
      summary_tbl,
      file = file.path(output_dir, "summary.csv"),
      sep = ",",
      row.names = FALSE,
      col.names = TRUE,
      quote = TRUE,
      na = "",
      qmethod = "double",
      fileEncoding = "UTF-8"
    )
    writeLines(
      c(
        paste0("DuckDB: ", duckdb_path),
        paste0("Export directory: ", output_dir),
        paste0("Export formats: ", paste(export_formats, collapse = ", ")),
        paste0("Tables exported: ", length(exported_files)),
        paste0("Table names: ", paste(summary_tables, collapse = ", ")),
        "",
        "Caution: CSV/TSV/XLSX exports may be re-read as numeric by default. Force accession/ID columns to character on import. Parquet is safer for programmatic reuse."
      ),
      file.path(output_dir, "summary.txt"),
      useBytes = TRUE
    )
    if (isTRUE(verbose)) {
      message("Exported summary files.")
    }
  }

  invisible(list(
    export_dir = output_dir,
    tables = selected_tables,
    files = exported_files,
    data = if (isTRUE(load_tables)) loaded_tables else NULL,
    summary = summary_tbl
  ))
}

#' Check BV-BRC data availability for selected bacterial taxa
#'
#' Performs a lightweight metadata-only query to summarize the data available
#' for one or more bacterial taxa before running the genome-download and
#' feature-processing workflows.
#'
#' By default, genome IDs and metadata are resolved through the BV-BRC Data API.
#' The legacy CLI path can be selected with `metadata_method = "cli"`.
#'
#' @param user_bacs Character vector. Mixed taxon IDs and/or species names.
#' @param base_dir Character. Project root. Used by the legacy CLI path.
#'   Default `"."`.
#' @param metadata_method Character. Metadata backend: `"api"` (default) or
#'   `"cli"`.
#' @param max_checkm_contam Numeric. Maximum allowed CheckM contamination
#'   (%) for the QC summary. Default `5`.
#' @param min_checkm_complete Numeric. Minimum allowed CheckM completeness
#'   (%) for the QC summary. Default `95`.
#' @param gc_deviations Numeric. Maximum SDs from the median GC content.
#'   Optional. Default `NULL`.
#' @param length_deviations Numeric. Maximum SDs from the median genome
#'   length. Optional. Default `NULL`.
#' @param cds_deviations Numeric. Maximum SDs from the median CDS count.
#'   Optional. Default `NULL`.
#' @param verbose Logical. If TRUE, print progress messages. Default `FALSE`.
#'
#' @return A tibble with one row per requested taxon containing summary
#'   statistics describing genome availability, sequencing status, AMR data
#'   availability, and the number of genomes passing metadata QC.
#'
#' @examples
#' \dontrun{
#' checkDataAvailability(
#'   c("Staphylococcus argenteus", "Streptococcus suis")
#' )
#'
#' checkDataAvailability(
#'   c("1280", "28901"),
#'   metadata_method = "api"
#' )
#' }
#'
#' @inheritParams prepareGenomes
#' @export
checkDataAvailability <- function(
    user_bacs,
    base_dir = ".",
    metadata_method = c("api", "cli"),
    max_checkm_contam = 5,
    min_checkm_complete = 95,
    gc_deviations = NULL,
    length_deviations = NULL,
    cds_deviations = NULL,
    verbose = FALSE,
    container_backend = "auto",
    container_images = NULL,
    container_cache = NULL
) {
  container_config <- .createContainerConfig(container_backend, container_images, container_cache)
  metadata_method <- match.arg(metadata_method)
  if (metadata_method == "cli") {
    container_config <- .prepareContainerImages(container_config, "danylmb/bvbrc:5.3")
  }
  base_dir <- normalizePath(base_dir, mustWork = FALSE)

  if (missing(user_bacs) || length(user_bacs) == 0L) {
    stop("`user_bacs` must contain at least one taxon ID or species name.")
  }

  user_bacs <- unique(trimws(as.character(user_bacs)))
  user_bacs <- user_bacs[nzchar(user_bacs)]

  if (!length(user_bacs)) {
    stop("`user_bacs` must contain at least one non-empty taxon ID or species name.")
  }

  if (isTRUE(verbose)) {
    message(
      "Checking BV-BRC data availability using metadata_method = \"",
      metadata_method,
      "\"."
    )
  }

  dplyr::bind_rows(
    purrr::map(
      user_bacs,
      .checkDataPerTaxon,
      base_dir = base_dir,
      metadata_method = metadata_method,
      max_checkm_contam = max_checkm_contam,
      min_checkm_complete = min_checkm_complete,
      gc_deviations = gc_deviations,
      length_deviations = length_deviations,
      cds_deviations = cds_deviations,
      verbose = verbose,
      container_config = container_config
    )
  )
}
