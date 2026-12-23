#' Drug class abbreviations
#'
#' A dataset mapping drug classes to their abbreviations.
#'
#' @format A data frame with `drug_class` and `class_abbr`.
#' @source Internal reference data
"class_abbr"

#' Clean drug names
#'
#' A dataset mapping original drug names to cleaned/standardized names.
#'
#' @format A data frame with `original_drug` and `cleaned_drug`.
#' @source Internal reference data
"clean_drug"

#' Cleaned BV-BRC country names
#'
#' A dataset mapping raw country entries to cleaned and standardized names.
#'
#' @format A data frame with `raw_country`, `n`, `raw_entry` and `clean_name`.
#' @source Internal reference data
"cleaned_bvbrc_countries"

#' Drug abbreviations
#'
#' A dataset mapping drug names to their abbreviations.
#'
#' @format A data frame with `drug` and `drug_abbr`.
#' @source Internal reference data
"drug_abbr"

#' Drug class mappings
#'
#' A dataset mapping drugs to their drug classes.
#'
#' @format A data frame with `drug` and `drug_class`.
#' @source Internal reference data
"drug_class"

#' BV-BRC genome counts with AMR records by species
#'
#' The `amr_genomes` counts from [checkDataAvailability()] queries run on
#' December 23, 2026 for the 289 species labels identified in the public BV-BRC AMR
#' phenotype and taxonomy release files. Counts reflect the API's good-quality
#' WGS or complete genome selection. They precede the metadata quality and
#' per-antibiotic filters used to select a modeling cohort.
#'
#' @format A named integer vector with one genome count per species.
#' @source BV-BRC Data API. The species roster was derived from the
#'   [public release files](https://www.bv-brc.org/docs/quick_references/ftp.html#release-notes).
#' @examples
#' data("species_counts_named")
#' summary(species_counts_named)
"species_counts_named"
