# Stata 19 Base Reference Manual — postest (Postestimation Selector)
# https://www.stata.com/manuals/rpostest.pdf
#
# GUI-only command with no CLI example in the manual; exercise a standard
# postestimation command (lincom) after [R] regress Example 1:
#   use auto.dta
#   regress mpg weight foreign
#   lincom weight

test_that("postest: lincom after regress on auto data", {
  res <- run_manual_example(
    c(
      'use "auto.dta", clear',
      "regress mpg weight foreign",
      "lincom weight"
    )
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "Model\\s+1619\\.2877\\s+2\\s+809\\.643849\\s+Prob\\s+>\\s+F\\s+=\\s+0\\.0000")
  expect_manual_output_match(res, "weight\\s+-\\.0065879\\s+\\.0006371\\s+-10\\.34\\s+0\\.000\\s+-\\.0078583\\s+-\\.0053175")
  expect_manual_output_match(res, "\\(\\s*1\\)\\s+weight\\s*=\\s*0")
  expect_manual_output_match(res, "\\(1\\)\\s+-\\.0065879\\s+\\.0006371\\s+-10\\.34\\s+0\\.000\\s+-\\.0078583\\s+-\\.0053175")
})
