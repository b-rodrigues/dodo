# Stata 19 Data Management Reference Manual — import dbase
# https://www.stata.com/manuals/dimportdbase.pdf
#
# Remarks:
#   use autornd
#   export dbase auto.dbf     // file auto.dbf saved
#   import dbase auto, clear  // (3 vars, 74 obs)

test_that("dimportdbase: manual example exports and reimports autornd", {
  skip("Binary dBase format not yet implemented")
  res <- run_manual_example(c(
    "use \"autornd.dta\"",
    "export dbase auto.dbf",
    "import dbase auto, clear",
    "describe",
    "list in 1/3"
  ), data = c("autornd"))
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "\\(1978 automobile data\\)")
  expect_manual_output_match(res, "file auto\\.dbf saved")
  expect_manual_output_match(res, "\\(3 vars, 74 obs\\)")
  expect_manual_output_match(res, "Observations:\\s+74")
  expect_manual_output_match(res, "Variables:\\s+3")
  expect_true(file.exists(file.path(res$workdir, "auto.dbf")))
  expect_gt(file.info(file.path(res$workdir, "auto.dbf"))$size, 0)
})

test_that("dimportdbase: R oracle confirms autornd dimensions and first observations", {
  d <- manual_read_df("autornd")
  raw <- haven::read_dta(manual_data_path("autornd"))
  expect_equal(dim(d), c(74L, 3L))
  expect_equal(attr(raw, "label"), "1978 automobile data")
  expect_equal(nrow(d), 74L)
  expect_equal(names(d), c("make", "weight", "mpg"))
})
