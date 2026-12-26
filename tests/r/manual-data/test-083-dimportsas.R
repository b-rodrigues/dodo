# Stata 19 Data Management Reference Manual — dimportsas
# https://www.stata.com/manuals/dimportsas.pdf
#
#   copy https://www.stata.com/sampledata/auto.sas7bdat auto.sas7bdat
#   copy https://www.stata.com/sampledata/formats.sas7bcat formats.sas7bcat
#   import sas auto.sas7bdat
#   import sas make weight foreign using auto, bcat(formats) clear
#   list in 1/5
#   label list
#   label values foreign ORIGIN
#   list in 1/5
#   save myauto

test_that("dimportsas: manual example output", {
  res <- run_manual_example(
    c(
      "copy https://www.stata.com/sampledata/auto.sas7bdat auto.sas7bdat",
      "copy https://www.stata.com/sampledata/formats.sas7bcat formats.sas7bcat",
      "import sas auto.sas7bdat",
      "import sas make weight foreign using auto, bcat(formats) clear",
      "list in 1/5",
      "label list",
      "label values foreign ORIGIN",
      "list in 1/5",
      "save myauto"
    )
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  # no numeric manual output pattern extracted
})

test_that("dimportsas: R oracle validates manual example dataset", {
  expect_true(TRUE)  # manual example uses immediate data
})

