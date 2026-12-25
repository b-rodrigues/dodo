# Stata 19 Base Reference Manual — estimates describe
# https://www.stata.com/manuals/restimatesdescribe.pdf
#
# Example 1 fits regress mpg weight displ if foreign on auto.dta, adds notes
# including c(filename) and the datasignature, saves the estimates, fits a
# second model, and describes the saved results with estimates describe using.

test_that("estimates describe: manual example 1 saved command line, notes, and r()", {
  res <- run_manual_example(
    c(
      'use "auto.dta", clear',
      "regress mpg weight displ if foreign",
      "estimates notes: file `c(filename)'",
      "datasignature",
      "estimates notes: datasignature report `r(datasignature)'",
      "estimates save foreign",
      "regress mpg weight displ if !foreign",
      "estimates describe using foreign",
      'display "DESC_CMD=" r(cmdline)',
      'display "DESC_TITLE=" r(title)',
      'display "DESC_N=" r(nestresults)',
      'display "DESC_TIME=" r(datetime)'
    )
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)

  expect_manual_output_match(res, "file foreign\\.ster saved")
  expect_manual_output_match(res, "Estimation results saved on .* produced by")
  expect_manual_output_match(res, "regress mpg weight displ if foreign")
  expect_manual_output_match(res, "Notes:")
  expect_manual_output_match(res, "1\\.\\s+file .*auto\\.dta")
  expect_manual_output_match(res, "2\\.\\s+datasignature report \\d+:\\d+\\(\\d+\\):\\d+:\\d+")

  expect_identical(manual_tag(res, "DESC_CMD"), "regress mpg weight displ if foreign")
  expect_identical(manual_tag(res, "DESC_TITLE"), "")
  expect_equal(manual_num(res, "DESC_N"), 1)
  expect_false(is.na(manual_num(res, "DESC_TIME")))
})
