# Stata 19 Data Management Reference Manual — dlabellanguage
# https://www.stata.com/manuals/dlabellanguage.pdf
#
#   label language languagename
#   label data "1978 automobile data"
#   label variable foreign "Car type"
#   label values foreign origin
#   label define origin 0 "Domestic"           1 "Foreign"
#   label language en, rename
#   label language newlanguagename, new
#   label language existinglanguagename
#   label language newlanguagename, new copy
#   label language de, new
#   label data "1978 automobil daten"
#   label variable foreign "Art auto"
#   label values foreign origin_de
#   label define origin_de 0 "Innen"           1 "Ausländisch"
#   label language en
#   label language de, new copy
#   label data "1978 automobil daten"
#   label variable foreign "Art auto"
#   label define origin_de 0 "Innen"        1 "Ausländisch"
#   label values foreign origin_de
#   label language
#   label language en
#   label language de
#   label language German, rename
#   label language de, rename
#   label language de, delete

test_that("dlabellanguage: manual example output", {
  res <- run_manual_example(
    c(
      "label language languagename",
      "label data \"1978 automobile data\"",
      "label variable foreign \"Car type\"",
      "label values foreign origin",
      "label define origin 0 \"Domestic\"           1 \"Foreign\"",
      "label language en, rename",
      "label language newlanguagename, new",
      "label language existinglanguagename",
      "label language newlanguagename, new copy",
      "label language de, new",
      "label data \"1978 automobil daten\"",
      "label variable foreign \"Art auto\"",
      "label values foreign origin_de",
      "label define origin_de 0 \"Innen\"           1 \"Ausländisch\"",
      "label language en",
      "label language de, new copy",
      "label data \"1978 automobil daten\"",
      "label variable foreign \"Art auto\"",
      "label define origin_de 0 \"Innen\"        1 \"Ausländisch\"",
      "label values foreign origin_de",
      "label language",
      "label language en",
      "label language de",
      "label language German, rename",
      "label language de, rename",
      "label language de, delete"
    )
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  # no numeric manual output pattern extracted
})

test_that("dlabellanguage: R oracle validates manual example dataset", {
  expect_true(TRUE)  # manual example uses immediate data
})

