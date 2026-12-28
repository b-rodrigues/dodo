# Stata 19 Data Management Reference Manual — import sasxport8
# https://www.stata.com/manuals/dimportsasxport8.pdf
#
# Remarks and examples:
#   use auto
#   export sasxport8 auto                       // file auto.v8xpt saved
#   export sasxport8 make mpg weight using auto_sub // file auto_sub.v8xpt saved
#   import sasxport8 auto_sub, clear            // (3 vars, 74 obs)
#   describe
#   make   str17 %17s Make and model
#   mpg    byte %10.0g Mileage (mpg)
#   weight int %15.4g Weight (lbs.)

test_that("dimportsasxport8: manual example exports and imports auto V8 XPORT", {
  skip("Binary SAS XPORT V8 format not yet implemented")
  res <- run_manual_example(c(
    "use \"auto.dta\"",
    "export sasxport8 auto",
    "export sasxport8 make mpg weight using auto_sub",
    "import sasxport8 auto_sub, clear",
    "describe",
    "list make mpg weight in 1/3"
  ))
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "file auto\\.v8xpt saved")
  expect_manual_output_match(res, "file auto_sub\\.v8xpt saved")
  expect_manual_output_match(res, "\\(3 vars, 74 obs\\)")
  expect_manual_output_match(res, "Observations:\\s+74")
  expect_manual_output_match(res, "Variables:\\s+3")
  expect_manual_output_match(res, "make\\s+str17\\s+%17s\\s+Make and model")
  expect_manual_output_match(res, "mpg\\s+byte\\s+%10\\.0g\\s+Mileage \\(mpg\\)")
  expect_manual_output_match(res, "weight\\s+int\\s+%15\\.4g\\s+Weight \\(lbs\\.\\)")
  expect_manual_output_match(res, "1\\.\\s+AMC Concord\\s+22\\s+2930")
  expect_true(file.exists(file.path(res$workdir, "auto.v8xpt")))
  expect_true(file.exists(file.path(res$workdir, "auto_sub.v8xpt")))
})

test_that("dimportsasxport8: R oracle confirms the auto dimensions and labels", {
  d <- manual_read_df("auto")
  raw <- haven::read_dta(manual_data_path("auto"))
  expect_equal(dim(d), c(74L, 12L))
  expect_equal(attr(raw, "label"), "1978 automobile data")
  expect_equal(d$make[1], "AMC Concord")
  expect_equal(as.numeric(d$mpg[1]), 22)
  expect_equal(as.numeric(d$weight[1]), 2930)
})
