# Build an offline species roster from the paired BV-BRC public release files:
# Rscript data_raw/make_species_counts.R path/to/genome_lineage path/to/PATRIC_genomes_AMR.txt path/to/roster.rda
# Use a separate output file to keep these release counts apart from the live snapshot.
# Release files are described at https://www.bv-brc.org/docs/quick_references/ftp.html.
args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 3L) {
  stop("Supply the genome_lineage file, AMR phenotype file, and output roster path.")
}

read_release <- function(path, columns) {
  tbl <- readr::read_tsv(
    path, quote = "",
    col_select = tidyselect::all_of(columns),
    col_types = readr::cols(.default = readr::col_character()),
    progress = FALSE
  )
  readr::stop_for_problems(tbl)
  tbl
}

lineage <- read_release(args[[1]], c("genome_id", "species", "taxon_lineage_ids"))
phenotypes <- read_release(args[[2]], "genome_id")

amr_ids <- unique(stats::na.omit(phenotypes$genome_id))
matched <- unique(lineage[
  lineage$genome_id %in% amr_ids &
    grepl("(^|;)2(;|$)", lineage$taxon_lineage_ids) &
    !is.na(lineage$species) & nzchar(lineage$species),
  c("genome_id", "species")
])
if (!nrow(matched) || anyDuplicated(matched$genome_id)) {
  stop("Expected matched bacterial genomes with one species assignment per genome.")
}

counts <- table(matched$species)
species_counts_named <- stats::setNames(as.integer(counts), names(counts))
save(species_counts_named, file = args[[3L]], compress = "xz", version = 2)
message(
  "AMR genome IDs: ", length(amr_ids),
  ". Named bacterial genomes matched: ", nrow(matched),
  ". Species: ", length(species_counts_named), "."
)
