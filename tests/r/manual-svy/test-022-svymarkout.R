# Stata 19 Survey Data Reference Manual — svymarkout
# https://www.stata.com/manuals/svysvymarkout.pdf
#
# Example 1: Programmer command svymarkout marking observations with missing
# survey design variables and storing s(weight).

test_that("svymarkout manual 022: example 1 marks missing svy design vars and sets s(weight)", {
  res <- run_manual_example(
    c(
      "clear",
      "set obs 10",
      "generate id = _n",
      "generate strata = cond(_n <= 5, 1, 2)",
      "generate psu = mod(_n - 1, 5) + 1",
      "generate w = 2.5",
      "generate y = _n",
      "replace strata = . in 2",
      "replace psu = . in 4",
      "replace w = . in 7",
      "svyset psu [pw=w], strata(strata)",
      "program drop _all",
      "program mysvyprogram, rclass",
      "  syntax varlist [if] [in]",
      "  marksample touse",
      "  svymarkout `touse'",
      "  quietly count if `touse'",
      "  return scalar kept = r(N)",
      "  return local wvar = s(weight)",
      "end",
      "mysvyprogram y",
      'display "KEPT=" r(kept)',
      'display "WVAR=" r(wvar)',
      "generate byte touse2 = 1",
      "svymarkout touse2",
      "quietly count if touse2 == 1",
      'display "DIRECT_KEPT=" r(N)',
      'display "DIRECT_SWEIGHT=" s(weight)'
    )
  )
  expect_identical(res$status, 0L, info = res$output)
  expect_manual_num_approx(res, "KEPT", 7, tol = 0)
  expect_identical(manual_tag(res, "WVAR"), "w")
  expect_manual_num_approx(res, "DIRECT_KEPT", 7, tol = 0)
  expect_identical(manual_tag(res, "DIRECT_SWEIGHT"), "w")
})
