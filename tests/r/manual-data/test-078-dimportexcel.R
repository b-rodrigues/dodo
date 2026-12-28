# Stata 19 Data Management Reference Manual — import excel
# https://www.stata.com/manuals/dimportexcel.pdf
#
# Examples:
#   use auto
#   export excel auto, firstrow(variables)   // file auto.xlsx saved
#   import excel auto.xlsx, firstrow clear   // (12 vars, 74 obs)
#   describe
#   import excel auto.xlsx, cellrange(:D70) firstrow clear // (4 vars, 69 obs)
#   describe
#   export excel auto.xls                    // file auto.xls saved
#   export excel make mpg weight using auto, replace // file auto.xlsx saved

test_that("dimportexcel: manual example exports auto and imports it back", {
  res <- run_manual_example(c(
    "use \"auto.dta\"",
    "export excel auto, firstrow(variables)",
    "import excel auto.xlsx, firstrow clear",
    "describe"
  ))
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "\\(1978 automobile data\\)")
  expect_manual_output_match(res, "file auto\\.xlsx saved")
  expect_manual_output_match(res, "\\(12 vars, 74 obs\\)")
  expect_manual_output_match(res, "make\\s+str17\\s+%17s\\s+make")
  expect_manual_output_match(res, "price\\s+int\\s+%10\\.0gc\\s+price")
  expect_manual_output_match(res, "mpg\\s+byte\\s+%10\\.0g\\s+mpg")
  expect_manual_output_match(res, "rep78\\s+byte\\s+%10\\.0g\\s+rep78")
  expect_manual_output_match(res, "headroom\\s+double\\s+%10\\.0g\\s+headroom")
  expect_manual_output_match(res, "trunk\\s+byte\\s+%10\\.0g\\s+trunk")
  expect_manual_output_match(res, "weight\\s+int\\s+%10\\.0gc\\s+weight")
  expect_manual_output_match(res, "length\\s+int\\s+%10\\.0g\\s+length")
  expect_manual_output_match(res, "turn\\s+byte\\s+%10\\.0g\\s+turn")
  expect_manual_output_match(res, "displacement\\s+int\\s+%10\\.0g\\s+displacement")
  expect_manual_output_match(res, "gear_ratio\\s+double\\s+%14\\.2f\\s+gear_ratio")
  expect_manual_output_match(res, "foreign\\s+str8\\s+%9s\\s+foreign")
  expect_true(file.exists(file.path(res$workdir, "auto.xlsx")))
})

test_that("dimportexcel: manual example imports a cell range", {
  res <- run_manual_example(c(
    "use \"auto.dta\"",
    "export excel auto, firstrow(variables)",
    "import excel auto.xlsx, cellrange(:D70) firstrow clear",
    "describe"
  ))
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "\\(4 vars, 69 obs\\)")
  expect_manual_output_match(res, "make\\s+str17\\s+%17s\\s+make")
  expect_manual_output_match(res, "price\\s+int\\s+%10\\.0gc\\s+price")
  expect_manual_output_match(res, "mpg\\s+byte\\s+%10\\.0g\\s+mpg")
  expect_manual_output_match(res, "rep78\\s+byte\\s+%10\\.0g\\s+rep78")
})

test_that("dimportexcel: manual example exports .xls and replaces .xlsx subset", {
  res <- run_manual_example(c(
    "use \"auto.dta\", clear",
    "export excel auto.xls",
    "export excel make mpg weight using auto, replace"
  ))
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "file auto\\.xls saved")
  expect_manual_output_match(res, "file auto\\.xlsx saved")
  expect_true(file.exists(file.path(res$workdir, "auto.xls")))
  expect_true(file.exists(file.path(res$workdir, "auto.xlsx")))
})

test_that("dimportexcel: R oracle confirms the auto dataset used in the exports", {
  d <- manual_read_df("auto")
  expect_equal(dim(d), c(74L, 12L))
  expect_equal(names(d), c("make", "price", "mpg", "rep78", "headroom", "trunk",
                           "weight", "length", "turn", "displacement",
                           "gear_ratio", "foreign"))
  expect_equal(d$make[1], "AMC Concord")
  expect_equal(d$price[1], 4099)
})
