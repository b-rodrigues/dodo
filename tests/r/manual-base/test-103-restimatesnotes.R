# Stata 19 Base Reference Manual — estimates notes
# https://www.stata.com/manuals/restimatesnotes.pdf
#
# Example 1 fits regress mpg weight displ if foreign on auto.dta, attaches notes
# for the data file and data signature, lists notes 1/2, drops note 2, and lists
# the remaining notes.

test_that("estimates notes: manual example 1 add, list, and drop notes", {
  res <- run_manual_example(
    c(
      'use "auto.dta", clear',
      "regress mpg weight displ if foreign",
      "estimates notes: file `c(filename)'",
      "datasignature",
      "estimates notes: datasignature report `r(datasignature)'",
      "estimates save foreign",
      "estimates notes list in 1/2",
      "estimates notes drop in 2",
      "estimates notes"
    )
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)

  expect_manual_output_match(res, "file foreign\\.ster saved")
  expect_manual_output_match(res, "1\\.\\s+file .*auto\\.dta")
  expect_manual_output_match(res, "2\\.\\s+datasignature report \\d+:\\d+\\(\\d+\\):\\d+:\\d+")
  expect_manual_output_match(res, "\\(1 note dropped\\)")
  expect_manual_output_match(res, "^\\s*1\\.\\s+file .*auto\\.dta")

  # Note 2 appears only in the 1/2 listing, not in the final notes listing.
  expect_equal(sum(grepl("datasignature report", res$lines)), 1L)
})
