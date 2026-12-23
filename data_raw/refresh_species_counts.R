# Run from the package root with the current amRdata checkout installed:
# Rscript data_raw/refresh_species_counts.R /path/to/availability-checkpoint.csv [path/to/roster.rda]
args <- commandArgs(trailingOnly = TRUE)
if (!length(args) || length(args) > 2L) {
  stop("Supply a checkpoint CSV path and, optionally, a roster .rda path.")
}

library(amRdata)
checkpoint <- args[[1]]
roster <- new.env(parent = emptyenv())
roster_path <- if (length(args) == 2L) args[[2L]] else "data/species_counts_named.rda"
load(roster_path, envir = roster)
species <- names(roster$species_counts_named)

read_counts <- function(path) {
  utils::read.csv(path, colClasses = c(query = "character", error = "character"))
}

query_species <- function(taxa, inputs = taxa) {
  result <- tryCatch(
    checkDataAvailability(user_bacs = inputs, metadata_method = "api"),
    error = identity
  )
  if (inherits(result, "error")) {
    return(data.frame(
      query = taxa, query_input = inputs, total_genomes = NA_integer_, amr_genomes = NA_integer_,
      qc_pass_genomes = NA_integer_, error = conditionMessage(result)
    ))
  }
  stopifnot(identical(result$query, inputs))
  counts <- data.frame(
    query = taxa, query_input = inputs,
    total_genomes = result$total_genomes, amr_genomes = result$amr_genomes,
    qc_pass_genomes = result$qc_pass_genomes, error = ""
  )
  counts
}

# The API rejected these two names. The release taxonomy records their IDs.
taxon_ids <- c("[Kluyvera] intestini" = "1898961", "Serratia sp. (in" = "616")

query_one <- function(taxon) {
  result <- query_species(taxon)
  id <- unname(taxon_ids[taxon])
  if (nzchar(result$error) && !is.na(id)) {
    result <- query_species(taxon, inputs = id)
  }
  result
}

counts <- if (file.exists(checkpoint)) read_counts(checkpoint) else NULL
if (!is.null(counts)) {
  stopifnot(all(counts$query %in% species), !anyDuplicated(counts$query))
  if (is.null(counts$query_input)) counts$query_input <- counts$query
  counts <- counts[!is.na(counts$amr_genomes) & !nzchar(counts$error), ]
}
pending <- setdiff(species, counts$query)
batches <- split(pending, ceiling(seq_along(pending) / 5L))

for (taxa in batches) {
  message("Querying ", paste(taxa, collapse = ", "))
  batch <- query_species(taxa)
  if (any(nzchar(batch$error))) {
    batch <- do.call(rbind, lapply(taxa, query_one))
  }
  counts <- rbind(counts, batch)
  utils::write.csv(counts, paste0(checkpoint, ".tmp"), row.names = FALSE)
  stopifnot(file.rename(paste0(checkpoint, ".tmp"), checkpoint))
}

if (!setequal(counts$query, species) || anyNA(counts$amr_genomes) || any(nzchar(counts$error))) {
  stop("Refresh incomplete. Rerun with the same checkpoint to retry failed queries.")
}

counts <- counts[match(species, counts$query), ]
stopifnot(all(counts$amr_genomes >= 0 & counts$amr_genomes <= counts$total_genomes))
species_counts_named <- stats::setNames(as.integer(counts$amr_genomes), counts$query)
save(species_counts_named, file = "data/species_counts_named.rda", compress = "xz", version = 2)
utils::write.csv(
  counts[c("query", "query_input", "total_genomes", "amr_genomes", "qc_pass_genomes")],
  "data_raw/species_availability.csv", row.names = FALSE
)
