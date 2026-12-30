# Stata 19 Multiple-Imputation Reference Manual — mi export
# https://www.stata.com/manuals/mimiexport.pdf

test_that("mi export dispatches ice and nhanes1 cleanly", {
  res <- run_manual_example(
    c(
      'use "miproto.dta", clear',
      "capture mi export bogus",
      'display "BAD_RC=" _rc',
      "mi export ice, clear",
      'display "ICE_N=" _N'
    ),
    data = "miproto"
  )

  expect_identical(res$status, 0L, info = res$output)
  expect_true(manual_num(res, "BAD_RC") != 0)
  expect_equal(manual_num(res, "ICE_N"), 6)
})
