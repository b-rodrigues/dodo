# Stata 19 Meta-Analysis Reference Manual — estat recovariance
# https://www.stata.com/manuals/metaestatrecovariance.pdf

test_that("estat recovariance after meta meregress and meta mvregress", {
  res <- run_manual_example(
    c(
      'use "schoolcal.dta", clear',
      "matrix B = (.a ,.5 \\ .5 ,.a)",
      "quietly meta meregress stdmdiff year_c || district: year_c, covariance(custom B) || school:, esvarvariable(var)",
      'display "ME_COV"',
      "estat recovariance",
      'display "RELEVELS=" r(relevels)',
      'display "ME_CORR"',
      "estat recovariance, correlation",
      'use "smokecess.dta", clear',
      "quietly meta mvregress y*, wcovvariables(v*) random(mle, covariance(exchangeable))",
      'display "MV_COV"',
      "estat recovariance",
      'display "MV_CORR"',
      "estat recovariance, correlation"
    ),
    data = c("schoolcal", "smokecess")
  )

  expect_identical(res$status, 0L, info = res$output)

  mec <- manual_section(res, "ME_COV", "ME_CORR")
  expect_manual_row_approx(mec, "^\\s*year_c\\s+", c(0.0010852), tol = 2e-4)
  expect_manual_row_approx(mec, "^\\s*_cons\\s+", c(0.0005426, 0.0010852), tol = 2e-4)
  expect_manual_row_approx(mec, "^\\s*_cons\\s+", c(0.0326401), tol = 1e-3)
  expect_manual_num_approx(res, "RELEVELS", 2, tol = 1e-12)

  mvc <- manual_section(res, "MV_COV", "MV_CORR")
  expect_manual_row_approx(mvc, "^\\s*yb\\s+", c(0.451656), tol = 5e-3)
  expect_manual_row_approx(mvc, "^\\s*yc\\s+", c(0.3690338, 0.451656), tol = 5e-3)

  mvcor <- manual_section(res, "MV_CORR")
  expect_manual_output_match(mvcor, "0\\.817|\\.817")
})
