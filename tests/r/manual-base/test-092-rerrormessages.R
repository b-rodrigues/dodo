# Stata 19 Base Reference Manual — Error messages
# https://www.stata.com/manuals/rerrormessages.pdf
#
# The entry's runnable examples are the three error responses:
#   lsit                 -> command lsit is unrecognized, r(199)
#   list myvar           -> variable myvar not found,       r(111)
#   test a=b             -> last estimates not found,       r(301)
# The manual's Example 1 (`search rc 301`) is interactive documentation lookup,
# but the three return codes and messages above are specified in the entry.

test_that("Error messages: unknown command, missing variable, and no estimates", {
  res <- run_manual_example(
    c(
      'use "auto.dta", clear',
      "capture noisily lsit",
      'display "RC_UNKNOWN=" _rc',
      "capture noisily list myvar",
      'display "RC_MISSING=" _rc',
      "capture noisily test a=b",
      'display "RC_NOEST=" _rc'
    )
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "lsit.*unrecognized")
  expect_manual_output_match(res, "myvar.*not found")
  expect_manual_output_match(res, "last estimates not found")

  expect_equal(manual_num(res, "RC_UNKNOWN"), 199)
  expect_equal(manual_num(res, "RC_MISSING"), 111)
  expect_equal(manual_num(res, "RC_NOEST"), 301)
})
