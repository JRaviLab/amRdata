test_that("every recognized drug has a class and abbreviation", {
  clean <- amRdata::clean_drug
  classes <- amRdata::drug_class
  drugs <- amRdata::drug_abbr
  codes <- amRdata::class_abbr
  used <- unique(clean$cleaned_drug[!is.na(clean$cleaned_drug)])

  expect_false(anyDuplicated(clean$original_drug) > 0L)
  expect_false(anyDuplicated(classes$drug) > 0L)
  expect_false(anyDuplicated(drugs$drug) > 0L)
  expect_false(anyDuplicated(drugs$drug_abbr) > 0L)
  expect_false(anyDuplicated(codes$drug_class) > 0L)
  expect_false(anyDuplicated(codes$class_abbr) > 0L)
  expect_true(all(used %in% classes$drug))
  expect_true(all(used %in% drugs$drug))
  expect_true(all(classes$drug_class[classes$drug %in% used] %in% codes$drug_class))
  expect_false(anyNA(classes$drug_class))
  expect_false(anyNA(drugs$drug_abbr))
  expect_false(anyNA(codes$class_abbr))
  expect_true(all(grepl("^[A-Z0-9-]+$", drugs$drug_abbr)))
  expect_true(all(grepl("^[A-Z0-9-]+$", codes$class_abbr)))
})

test_that("expanded antibiotic names resolve to complete labels", {
  raw <- c(
    "apramycin", "benzylpenicillin", "cefaclor", "cefixime", "cefmetazole",
    "cefoperazone/sulbactam", "cefovecin", "dicloxacillin", "enrofloxacin",
    "marbofloxacin", "polymyxin B", "sulfamethazine", "temocillin", "tylosin",
    "virginiamycin"
  )
  expected <- c(
    "apramycin", "benzylpenicillin", "cefaclor", "cefixime", "cefmetazole",
    "cefoperazone-sulbactam", "cefovecin", "dicloxacillin", "enrofloxacin",
    "marbofloxacin", "polymyxin_b", "sulfamethazine", "temocillin", "tylosin",
    "virginiamycin"
  )
  clean <- amRdata::clean_drug
  names <- clean$cleaned_drug[match(raw, clean$original_drug)]
  expect_identical(names, expected)
  classes <- amRdata::drug_class$drug_class[match(names, amRdata::drug_class$drug)]
  expect_false(anyNA(classes))
  expect_false(anyNA(amRdata::drug_abbr$drug_abbr[match(names, amRdata::drug_abbr$drug)]))
  expect_false(anyNA(amRdata::class_abbr$class_abbr[match(classes, amRdata::class_abbr$drug_class)]))
})

test_that("packaged drug tables match their source and detect stale data", {
  root <- test_path("..", "..")
  script <- file.path(root, "data_raw", "check_data.R")
  skip_if_not(file.exists(script), "Source TSVs are excluded from built packages")
  checker <- new.env(parent = baseenv())
  sys.source(script, envir = checker)
  expect_true(checker$checkDrugData(root))

  fixture <- tempfile("drug-data-")
  dir.create(file.path(fixture, "data_raw"), recursive = TRUE)
  dir.create(file.path(fixture, "data"))
  on.exit(unlink(fixture, recursive = TRUE), add = TRUE)
  for (name in c("clean_drug", "drug_class", "drug_abbr", "class_abbr")) {
    file.copy(file.path(root, "data_raw", paste0(name, ".tsv")),
              file.path(fixture, "data_raw"))
    file.copy(file.path(root, "data", paste0(name, ".rda")),
              file.path(fixture, "data"))
  }
  source <- file.path(fixture, "data_raw", "clean_drug.tsv")
  cat("new_test_alias\tamikacin\n", file = source, append = TRUE)
  expect_error(checker$checkDrugData(fixture), "clean_drug package data differs", fixed = TRUE)
})
