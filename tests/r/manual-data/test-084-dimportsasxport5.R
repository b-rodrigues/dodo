# Stata 19 Data Management Reference Manual — import sasxport5
# https://www.stata.com/manuals/dimportsasxport5.pdf
#
# Example 1: Exporting data to XPORT files
#   use auto
#   export sasxport5 make mpg weight using auto_sub // file auto_sub.xpt saved
#   export sasxport5 auto, rename
#   the following variable(s) were renamed in the output file:
#       displacement -> DISPLACE
#       gear_ratio -> GEAR_RAT
#   file auto.xpt saved
#   file formats.xpf saved
#   export sasxport5 auto, rename replace vallabfile(both)
#   file auto.xpt saved; file auto.sas saved; file formats.xpf saved
# Example 2: Describing XPORT files
#   import sasxport5 auto, describe
# Example 3: Importing XPORT files
#   import sasxport5 auto, clear

test_that("dimportsasxport5: manual example 1 exports subsets and value labels", {
  skip("Binary SAS XPORT V5 format not yet implemented")
  res <- run_manual_example(c(
    "use \"auto.dta\"",
    "export sasxport5 make mpg weight using auto_sub",
    "export sasxport5 auto, rename",
    "export sasxport5 auto, rename replace vallabfile(both)"
  ))
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "file auto_sub\\.xpt saved")
  expect_manual_output_match(res, "the following variable\\(s\\) were renamed in the output file:")
  expect_manual_output_match(res, "displacement\\s+->\\s+DISPLACE")
  expect_manual_output_match(res, "gear_ratio\\s+->\\s+GEAR_RAT")
  expect_manual_output_match(res, "file auto\\.xpt saved")
  expect_manual_output_match(res, "file auto\\.sas saved")
  expect_manual_output_match(res, "file formats\\.xpf saved")
  expect_true(file.exists(file.path(res$workdir, "auto_sub.xpt")))
  expect_true(file.exists(file.path(res$workdir, "auto.xpt")))
  expect_true(file.exists(file.path(res$workdir, "auto.sas")))
  expect_true(file.exists(file.path(res$workdir, "formats.xpf")))
})

test_that("dimportsasxport5: manual example 2 describes auto.xpt contents", {
  skip("Binary SAS XPORT V5 format not yet implemented")
  res <- run_manual_example(c(
    "use \"auto.dta\"",
    "export sasxport5 auto, rename",
    "import sasxport5 auto, describe"
  ))
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "data from auto\\.xpt, member\\(auto\\)")
  expect_manual_output_match(res, "obs:\\s+74")
  expect_manual_output_match(res, "vars:\\s+12")
  expect_manual_output_match(res, "size:\\s+8,140")
  expect_manual_output_match(res, "make\\s+str18\\s+Make and model")
  expect_manual_output_match(res, "price\\s+numeric\\s+Price")
  expect_manual_output_match(res, "mpg\\s+numeric\\s+Mileage \\(mpg\\)")
  expect_manual_output_match(res, "rep78\\s+numeric\\s+Repair record 1978")
  expect_manual_output_match(res, "displace\\s+numeric\\s+Displacement \\(cu\\. in\\.\\)")
  expect_manual_output_match(res, "gear_rat\\s+numeric\\s+Gear ratio")
  expect_manual_output_match(res, "foreign\\s+numeric\\s+origin\\s+Car origin")
})

test_that("dimportsasxport5: manual example 3 imports auto.xpt", {
  skip("Binary SAS XPORT V5 format not yet implemented")
  res <- run_manual_example(c(
    "use \"auto.dta\"",
    "export sasxport5 auto, rename",
    "import sasxport5 auto, clear",
    "describe",
    "list make weight foreign in 1/3"
  ))
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "Observations:\\s+74")
  expect_manual_output_match(res, "Variables:\\s+12")
  expect_manual_output_match(res, "1\\.\\s+AMC Concord\\s+2930\\s+Domestic")
  expect_manual_output_match(res, "2\\.\\s+AMC Pacer\\s+3350\\s+Domestic")
})

test_that("dimportsasxport5: R oracle confirms the auto dataset values", {
  d <- manual_read_df("auto")
  expect_equal(dim(d), c(74L, 12L))
  expect_equal(d$make[1], "AMC Concord")
  expect_equal(d$weight[1:3], c(2930, 3350, 2640))
  expect_equal(as.numeric(d$foreign[1]), 0)
})
