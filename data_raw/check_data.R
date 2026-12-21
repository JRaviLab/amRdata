# Run from the package root: Rscript data_raw/check_data.R
checkDrugData <- function(root = ".") {
  tables <- c("clean_drug", "drug_class", "drug_abbr", "class_abbr")
  for (name in tables) {
    source <- utils::read.delim(
      file.path(root, "data_raw", paste0(name, ".tsv")),
      colClasses = "character", na.strings = "", fileEncoding = "UTF-8",
      check.names = FALSE
    )
    packaged <- new.env(parent = emptyenv())
    load(file.path(root, "data", paste0(name, ".rda")), envir = packaged)
    if (!identical(lapply(source, as.character),
                   lapply(packaged[[name]], as.character))) {
      stop(name, " package data differs from its source TSV. ",
           "Run source(\"data_raw/make_data.R\") and commit data/*.rda.",
           call. = FALSE)
    }
  }
  invisible(TRUE)
}

if (sys.nframe() == 0L) {
  checkDrugData()
  cat("Drug package data matches source TSVs.\n")
}
