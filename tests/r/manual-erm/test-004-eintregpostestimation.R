# Stata 19 Extended Regression Models Reference Manual — eintreg postestimation
# https://www.stata.com/manuals/ermeintregpostestimation.pdf

test_that("ERM manual 004 eintregpostestimation: margins, test, lincom, and estat work", {
  res <- run_manual_example(
    c(
      'use "class10.dta", clear',
      "eintreg gpal gpau income, endogenous(hsgpa = income i.hscomp)",
      'display "M_BEGIN"',
      "margins, at(hsgpa=(2 3)) contrast(at(r) effects nowald)",
      'display "TEST_BEGIN"',
      "test hsgpa = 1",
      'display "LINCOM_BEGIN"',
      "lincom [gpal]hsgpa",
      'display "IC_BEGIN"',
      "estat ic",
      'display "SUM_BEGIN"',
      "estat summarize",
      'display "VCE_BEGIN"',
      "estat vce"
    ),
    data = "class10"
  )

  expect_identical(res$status, 0L, info = res$output)

  m <- manual_section(res, "M_BEGIN", "TEST_BEGIN")
  expect_manual_output_match(m, "Number of obs\\s*=\\s*1,528")
  expect_manual_row_approx(m, "\\(2 vs 1\\)", c(1.111672, 0.1407083, 7.90, 0.000), tol = 1e-3, label = "eintreg margins contrast")

  tst <- manual_section(res, "TEST_BEGIN", "LINCOM_BEGIN")
  expect_manual_output_match(tst, "chi2\\(\\s*1\\)\\s*=")
  expect_manual_output_match(tst, "Prob > chi2\\s*=")

  lc <- manual_section(res, "LINCOM_BEGIN", "IC_BEGIN")
  expect_manual_row_approx(lc, "\\(1\\)", c(1.111672, 0.1407083), tol = 1e-3, label = "eintreg lincom")

  ic <- manual_section(res, "IC_BEGIN", "SUM_BEGIN")
  expect_manual_output_match(ic, "AIC")
  expect_manual_output_match(ic, "BIC")

  sm <- manual_section(res, "SUM_BEGIN", "VCE_BEGIN")
  expect_manual_output_match(sm, "hsgpa")

  vc <- manual_section(res, "VCE_BEGIN")
  expect_manual_output_match(vc, "Covariance matrix")
})
