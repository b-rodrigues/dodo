# Stata 19 Data Management Reference Manual — import sas
# https://www.stata.com/manuals/dimportsas.pdf
#
# Example 1: Importing a SAS file into Stata
#   copy https://www.stata.com/sampledata/auto.sas7bdat auto.sas7bdat
#   copy https://www.stata.com/sampledata/formats.sas7bcat formats.sas7bcat
#   import sas auto.sas7bdat                    // (12 vars, 74 obs)
#   import sas make weight foreign using auto, bcat(formats) clear // (3 vars, 74 obs)
#   list in 1/5
#   label list                                  // ORIGIN: 0 Domestic 1 Foreign
#   label values foreign ORIGIN
#   list in 1/5
#   save myauto                                 // file myauto.dta saved

test_that("dimportsas: manual example 1 imports SAS data and value labels", {
  skip("Binary SAS7BDAT format not yet implemented")
  sas <- manual_cached_url("https://www.stata.com/sampledata/auto.sas7bdat",
                           "auto.sas7bdat")
  bcat <- manual_cached_url("https://www.stata.com/sampledata/formats.sas7bcat",
                            "formats.sas7bcat")
  res <- run_manual_example(
    c(
      "import sas auto.sas7bdat",
      "import sas make weight foreign using auto, bcat(formats) clear",
      "list in 1/5",
      "label list",
      "label values foreign ORIGIN",
      "list in 1/5",
      "save myauto"
    ),
    local_files = list("auto.sas7bdat" = sas, "formats.sas7bcat" = bcat)
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "\\(12 vars, 74 obs\\)")
  expect_manual_output_match(res, "\\(3 vars, 74 obs\\)")
  expect_manual_output_match(res, "1\\.\\s+AMC Concord\\s+2930\\s+0")
  expect_manual_output_match(res, "2\\.\\s+AMC Pacer\\s+3350\\s+0")
  expect_manual_output_match(res, "3\\.\\s+AMC Spirit\\s+2640\\s+0")
  expect_manual_output_match(res, "4\\.\\s+Buick Century\\s+3250\\s+0")
  expect_manual_output_match(res, "5\\.\\s+Buick Electra\\s+4080\\s+0")
  expect_manual_output_match(res, "ORIGIN:")
  expect_manual_output_match(res, "0\\s+Domestic")
  expect_manual_output_match(res, "1\\s+Foreign")
  expect_manual_output_match(res, "1\\.\\s+AMC Concord\\s+2930\\s+Domestic")
  expect_manual_output_match(res, "5\\.\\s+Buick Electra\\s+4080\\s+Domestic")
  expect_manual_output_match(res, "file myauto\\.dta saved")
  expect_true(file.exists(file.path(res$workdir, "myauto.dta")))
})

test_that("dimportsas: R oracle confirms the auto dimensions and first values", {
  d <- manual_read_df("auto")
  expect_equal(dim(d), c(74L, 12L))
  expect_equal(d$make[1:5],
               c("AMC Concord", "AMC Pacer", "AMC Spirit", "Buick Century",
                 "Buick Electra"))
  expect_equal(d$weight[1:5], c(2930, 3350, 2640, 3250, 4080))
})
