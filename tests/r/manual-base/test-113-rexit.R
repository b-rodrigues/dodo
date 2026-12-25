# Stata 19 Base Reference Manual — exit
# https://www.stata.com/manuals/rexit.pdf
#
# Remarks:
#   replace mpg = mpg + 1
#   exit                         -> no; dataset in memory has changed since last saved, r(4)
#   exit, clear                  -> exits despite unsaved changes

test_that("exit: refuses unsaved changes and reports r(4)", {
  res <- run_manual_example(
    c(
      'use "auto.dta", clear',
      "replace mpg = mpg + 1",
      "capture noisily exit, STATA",
      'display "EXIT_RC=" _rc'
    )
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "no; dataset in memory has changed since last saved")
  expect_manual_output_match(res, "r\\(4\\)")
  expect_equal(manual_num(res, "EXIT_RC"), 4)
})

test_that("exit: clear exits and stops executing the do-file", {
  res <- run_manual_example(
    c(
      'use "auto.dta", clear',
      'display "BEFORE_EXIT"',
      "exit, clear",
      'display "AFTER_EXIT"'
    )
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "^BEFORE_EXIT\\s*$")
  expect_false(any(grepl("AFTER_EXIT", res$lines)))
})
