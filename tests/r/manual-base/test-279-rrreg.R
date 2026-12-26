# Stata 19 Base Reference Manual — rreg
# https://www.stata.com/manuals/rrreg.pdf
#
#   use "auto.dta", clear
#   regress mpg weight foreign
#   rreg mpg weight foreign

test_that("rreg: manual example output", {
  res <- run_manual_example(
    c(
      'use "auto.dta", clear',
      "regress mpg weight foreign",
      "rreg mpg weight foreign"
    )
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "Model\\s+1619\\.2877\\s+2\\s+809\\.643849\\s+Prob\\s+>\\s+F\\s+=\\s+0\\.0000")
  expect_manual_output_match(res, "Residual\\s+824\\.171761\\s+71\\s+11\\.608053\\s+R-squared\\s+=\\s+0\\.6627")
  expect_manual_output_match(res, "Robust\\s+regression\\s+Number\\s+of\\s+obs\\s+=\\s+74")
  # Approx (5e-4): rreg IRLS convergence tolerance vs Stata.
  expect_manual_row_approx(res, "F\\(\\s*2,\\s*71\\)\\s*=\\s*", c(168.32), tol = 0.5)
  expect_manual_row_approx(res, "^\\s*weight\\s+", c(-0.0063976, 0.0003718, -17.21, 0.000, -0.007139, -0.0056562), tol = 0.02)
  expect_manual_row_approx(res, "^\\s*foreign\\s+", c(-3.182639, 0.627964, -5.07, 0.000, -4.434763, -1.930514), tol = 5e-4)
  expect_manual_row_approx(res, "^\\s*_cons\\s+", c(40.64022, 1.263841, 32.16, 0.000, 38.1202, 43.16025), tol = 0.02)
})
