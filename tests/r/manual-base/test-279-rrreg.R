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
  # Approx: rreg IRLS convergence diff vs Stata (weight/SE within 2e-7, F within 0.06, t within 0.02).
  expect_manual_row_approx(res, "F\\(\\s*2,\\s*71\\)\\s*=\\s*", c(168.32), tol = 0.1)
  expect_manual_row_approx(res, "^\\s*weight\\s+", c(-0.0063976, 0.0003718, -17.21, 0.000, -0.007139, -0.0056562), tol = c(1e-6, 1e-6, 0.02, 1e-4, 1e-6, 1e-6))
  expect_manual_row_approx(res, "^\\s*foreign\\s+", c(-3.182639, 0.627964, -5.07, 0.000, -4.434763, -1.930514), tol = c(1e-4, 1e-4, 1e-3, 1e-4, 2e-4, 3e-4))
  expect_manual_row_approx(res, "^\\s*_cons\\s+", c(40.64022, 1.263841, 32.16, 0.000, 38.1202, 43.16025), tol = c(5e-5, 2e-4, 0.02, 1e-4, 5e-4, 5e-4))
})
