# Stata 19 Multilevel Mixed-Effects Reference Manual — estat recovariance
# https://www.stata.com/manuals/meestatrecovariance.pdf
#
# Cross-referenced example:
# - Example 1 in [ME] mixed postestimation (pig.dta)

test_that("ME manual 005 estat recovariance: pig.dta correlation and covariance matrices match manual", {
  res <- run_manual_example(
    c(
      'use "pig.dta", clear',
      'mixed weight week || id: week, covariance(unstructured)',
      'display "CORR_BEGIN"',
      'estat recovariance, correlation',
      'display "R_LEVELS=" r(relevels)',
      'display "COV_BEGIN"',
      'estat recovariance',
      'display "COV11=" %12.7f r(Cov2)[1,1]',
      'display "COV22=" %12.7f r(Cov2)[2,2]',
      'display "COV12=" %12.7f r(Cov2)[1,2]'
    ),
    data = "pig"
  )

  expect_identical(res$status, 0L, info = res$output)

  corr <- manual_section(res, "CORR_BEGIN", "COV_BEGIN")
  expect_manual_output_match(corr, "Random-effects correlation matrix for level id")
  expect_manual_row_approx(corr, "^\\s*week\\s+", 1, tol = 1e-4, label = "corr week")
  expect_manual_row_approx(corr, "^\\s*_cons\\s+", c(-0.0618257, 1), tol = 1e-3, label = "corr _cons")
  expect_equal(manual_num(corr, "R_LEVELS"), 1)

  cov <- manual_section(res, "COV_BEGIN")
  expect_manual_output_match(cov, "Random-effects covariance matrix for level id")
  expect_manual_num_approx(cov, "COV11", 0.3715251, tol = 1e-3)
  expect_manual_num_approx(cov, "COV22", 6.823363, tol = 1e-2)
  expect_manual_num_approx(cov, "COV12", -0.0984378, tol = 2e-3)
})
