# Stata 19 Data Management Reference Manual — label language
# https://www.stata.com/manuals/dlabellanguage.pdf
#
# Creating labels in the first language:
#   label data "1978 automobile data"
#   label variable foreign "Car type"
#   label values foreign origin
#   label define origin 0 "Domestic" 1 "Foreign"
#   label language en, rename
#
# Creating a new language from a clean slate:
#   label language de, new
#   label data "1978 automobil daten"
#   label variable foreign "Art auto"
#   label values foreign origin_de
#   label define origin_de 0 "Innen" 1 "Ausländisch"
#
# Creating labels from a previously existing language:
#   label language en
#   label language de2, new copy
#
# Switching, renaming, deleting:
#   label language
#   label language en
#   label language de2, rename
#   label language de2, rename
#   label language de2, delete

test_that("dlabellanguage: manual example creates English labels and renames the language", {
  res <- run_manual_example(c(
    "sysuse auto, clear",
    "label data \"1978 automobile data\"",
    "label variable foreign \"Car type\"",
    "label values foreign origin",
    "label define origin 0 \"Domestic\" 1 \"Foreign\", replace",
    "label language en, rename",
    "describe",
    "label list origin",
    "label language"
  ))
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "1978 automobile data")
  expect_manual_output_match(res, "foreign\\s+byte\\s+%8\\.0g\\s+origin\\s+Car type")
  expect_manual_output_match(res, "origin:")
  expect_manual_output_match(res, "0\\s+Domestic")
  expect_manual_output_match(res, "1\\s+Foreign")
  expect_manual_output_match(res, "en")
})

test_that("dlabellanguage: manual example creates German labels from a clean slate", {
  res <- run_manual_example(c(
    "sysuse auto, clear",
    "label data \"1978 automobile data\"",
    "label variable foreign \"Car type\"",
    "label values foreign origin",
    "label define origin 0 \"Domestic\" 1 \"Foreign\", replace",
    "label language en, rename",
    "label language de, new",
    "describe foreign",
    "label data \"1978 automobil daten\"",
    "label variable foreign \"Art auto\"",
    "label values foreign origin_de",
    "label define origin_de 0 \"Innen\" 1 \"Ausländisch\"",
    "describe",
    "label list origin_de",
    "label language"
  ))
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "1978 automobil daten")
  expect_manual_output_match(res, "foreign\\s+byte\\s+%8\\.0g\\s+origin_de\\s+Art auto")
  expect_manual_output_match(res, "origin_de:")
  expect_manual_output_match(res, "0\\s+Innen")
  expect_manual_output_match(res, "1\\s+Ausländisch")
  expect_manual_output_match(res, r"(en\n.*de|de\n.*en)")
})

test_that("dlabellanguage: manual example copies an existing language and translates it", {
  res <- run_manual_example(c(
    "sysuse auto, clear",
    "label data \"1978 automobile data\"",
    "label variable foreign \"Car type\"",
    "label values foreign origin",
    "label define origin 0 \"Domestic\" 1 \"Foreign\", replace",
    "label language en, rename",
    "label language en",
    "label language de, new copy",
    "describe foreign",
    "label data \"1978 automobil daten\"",
    "label variable foreign \"Art auto\"",
    "label define origin_de 0 \"Innen\" 1 \"Ausländisch\"",
    "label values foreign origin_de",
    "describe",
    "label list"
  ))
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  # The copy starts with the English labels still attached.
  expect_manual_output_match(res, "foreign\\s+byte\\s+%8\\.0g\\s+origin\\b")
  expect_manual_output_no_match(res, "Art auto")
  expect_manual_output_match(res, "foreign\\s+byte\\s+%8\\.0g\\s+origin_de\\s+Art auto")
  expect_manual_output_match(res, "0\\s+Innen")
  expect_manual_output_match(res, "1\\s+Ausländisch")
})

test_that("dlabellanguage: manual example switches, renames, and deletes languages", {
  res <- run_manual_example(c(
    "sysuse auto, clear",
    "label data \"1978 automobile data\"",
    "label variable foreign \"Car type\"",
    "label values foreign origin",
    "label define origin 0 \"Domestic\" 1 \"Foreign\", replace",
    "label language en, rename",
    "label language de, new copy",
    "label data \"1978 automobil daten\"",
    "label variable foreign \"Art auto\"",
    "label language",
    "label language en",
    "describe foreign",
    "label language de, rename",
    "label language German, rename",
    "label language",
    "label language German, rename",
    "label language de, rename",
    "label language de, delete",
    "label language"
  ))
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "foreign\\s+byte\\s+%8\\.0g\\s+origin\\s+Car type")
  expect_manual_output_match(res, "German")
  expect_manual_output_no_match(res, "\\bde\\b")
})
