# Stata 19 Multiple-Imputation Reference Manual — mi import
# https://www.stata.com/manuals/mimiimport.pdf

test_that("mi import dispatches subcommands and validates invalid subcommand", {
  res <- run_manual_example(
    c(
      'use "wi.dta", clear',
      "capture mi import bogus",
      'display "BAD_RC=" _rc',
      "mi import wide, imputed(b=b1 b2 c=c1 c2) drop",
      "mi query",
      'display "STYLE=" r(style)'
    ),
    data = "wi"
  )

  expect_identical(res$status, 0L, info = res$output)
  expect_true(manual_num(res, "BAD_RC") != 0)
  expect_identical(manual_tag(res, "STYLE"), "wide")
})
