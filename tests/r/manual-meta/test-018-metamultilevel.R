# Stata 19 Meta-Analysis Reference Manual — meta multilevel
# https://www.stata.com/manuals/metametamultilevel.pdf
#
# Examples 1-2: three-level random-intercepts model (matching meta meregress)
# and sensitivity analysis with relevels(..., sd()) + estimates table.

test_that("meta multilevel examples 1-2: three-level and sensitivity analysis", {
  res <- run_manual_example(
    c(
      'use "schoolcal.dta", clear',
      'display "EX1"',
      "meta multilevel stdmdiff, relevels(district school) essevariable(se)",
      'display "EX2A"',
      "meta multilevel stdmdiff, relevels(district school, sd(.2550724 .)) essevariable(se) nolog noheader",
      'display "EX2B"',
      "matrix val = (.01, .08, .18, .3, .6)",
      "forvalues i=1/5 {",
      "  quietly meta multilevel stdmdiff, relevels(district school, sd(. `=val[1,`i']')) essevariable(se)",
      "  estimates store fixsd`i'",
      "}",
      "estimates table _all, stats(sd2) keep(stdmdiff:_cons) b(%8.3f) se(%8.3f)",
      'display "EX2C"',
      "estimates table _all, stats(sd2) keep(lns1_1_1:_cons) b(%8.3f) eform"
    ),
    data = "schoolcal"
  )

  expect_identical(res$status, 0L, info = res$output)

  e1 <- manual_section(res, "EX1", "EX2A")
  expect_manual_output_match(e1, "Number of obs\\s+=\\s+56")
  expect_manual_output_match(e1, "Log restricted-likelihood\\s+=\\s+-7\\.9587")
  expect_manual_row_approx(e1, "^\\s*_cons\\s+", c(0.1847132, 0.0845559, 2.18, 0.029, 0.0189866, 0.3504397), tol = 1e-3)
  expect_manual_output_match(e1, "Q_M = chi2\\(55\\) =\\s+578\\.86\\s+Prob > Q_M =\\s+0\\.0000")
  expect_manual_row_approx(e1, "sd\\(_cons\\)", c(0.2550724), tol = 1e-3)

  e2a <- manual_section(res, "EX2A", "EX2B")
  expect_manual_row_approx(e2a, "^\\s*_cons\\s+", c(0.1847132, 0.0845559, 2.18, 0.029, 0.0189866, 0.3504397), tol = 1e-3)
  expect_manual_output_match(e2a, "\\.2550724\\*|0\\.2550724\\*")
  expect_manual_row_approx(e2a, "sd\\(_cons\\)", c(0.1809324), tol = 1e-3)

  e2b <- manual_section(res, "EX2B", "EX2C")
  expect_manual_row_approx(e2b, "^\\s*_cons\\s+", c(0.196, 0.193, 0.185, 0.172, 0.123), tol = 3e-3)
  expect_manual_row_approx(e2b, "^\\s*sd2\\s+", c(0.010, 0.080, 0.180, 0.300, 0.600), tol = 1e-3)

  e2c <- manual_section(res, "EX2C")
  expect_manual_row_approx(e2c, "^\\s*_cons\\s+", c(0.288, 0.278, 0.255, 0.215, 0.000), tol = 3e-3)
})
