# Stata 19 Meta-Analysis Reference Manual — estat sd
# https://www.stata.com/manuals/metaestatsd.pdf

test_that("estat sd after meta meregress and meta mvregress incl. variance and post", {
  res <- run_manual_example(
    c(
      'use "schoolcal.dta", clear',
      "matrix B = (.a ,.5 \\ .5 ,.a)",
      "quietly meta meregress stdmdiff year_c || district: year_c, covariance(custom B) || school:, esvarvariable(var)",
      'display "ME_VAR"',
      "estat sd, variance",
      'use "telomerase.dta", clear',
      "quietly meta mvregress y*, wsevariables(s*) wcorrelation(0) variance",
      'display "MV_SD"',
      "estat sd",
      'display "MV_POST"',
      "estat sd, post",
      'display "POST_CMD=" e(cmd)'
    ),
    data = c("schoolcal", "telomerase")
  )

  expect_identical(res$status, 0L, info = res$output)

  mev <- manual_section(res, "ME_VAR", "MV_SD")
  expect_manual_row_approx(mev, "var\\(year_c _cons\\)", c(0.0010852), tol = 2e-4)
  expect_manual_row_approx(mev, "cov\\(year_c,_cons\\)", c(0.0005426), tol = 2e-4)
  expect_manual_row_approx(mev, "var\\(_cons\\)", c(0.0326401), tol = 1e-3)

  mvs <- manual_section(res, "MV_SD", "MV_POST")
  expect_manual_row_approx(mvs, "sd\\(y1\\)", c(0.4497009), tol = 5e-3)
  expect_manual_row_approx(mvs, "sd\\(y2\\)", c(1.607277), tol = 1e-2)
  expect_manual_row_approx(mvs, "corr\\(y1,y2\\)", c(-0.9999998), tol = 5e-3)

  expect_identical(manual_tag(res, "POST_CMD"), "estat sd")
})
