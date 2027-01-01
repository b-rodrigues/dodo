# Stata 19 Multiple-Imputation Reference Manual — mi varying
# https://www.stata.com/manuals/mimivarying.pdf

test_that("mi varying detects imputed nonvarying, passive nonvarying, and unregistered varying", {
  res <- run_manual_example(
    c(
      'use "miproto.dta", clear',
      "mi varying",
      'display "OK_I=[" r(ivars) "]"',
      'display "OK_P=[" r(pvars) "]"',
      'display "OK_U=[" r(uvars_v) "]"',
      "drop _all",
      "input a b c",
      "1 2 3",
      "4 . 6",
      "end",
      "mi set flong",
      "mi register imputed b",
      "mi set M = 2",
      "replace c = 99 if _mi_m == 1 & _mi_id == 2",
      "mi varying, noupdate",
      'display "BAD_I=[" r(ivars) "]"',
      'display "BAD_U=[" r(uvars_v) "]"'
    ),
    data = "miproto"
  )

  expect_identical(res$status, 0L, info = res$output)
  expect_identical(manual_tag(res, "OK_I"), "[]")
  expect_identical(manual_tag(res, "OK_P"), "[]")
  expect_identical(manual_tag(res, "OK_U"), "[]")
  expect_identical(manual_tag(res, "BAD_I"), "[b]")
  expect_identical(manual_tag(res, "BAD_U"), "[c]")
})
