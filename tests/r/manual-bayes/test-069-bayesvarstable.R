# Stata 19 Bayesian Analysis Reference Manual — bayesvarstable
# https://www.stata.com/manuals/bayesbayesvarstable.pdf
#
# Example 1: Stable VAR model
#   use lutkepohl2, clear
#   tsset qtr
#   bayes, rseed(17) nomodelsummary:
#       var dln_inv dln_inc dln_consump if qtr>=tq(1961q2) & qtr<=tq(1978q4)
#   bayes, saving(bvarex1)
#   bayesvarstable
#   bayesvarstable, hpd clevel(80)
# The manual reports first eigenvalue modulus .7295294 (SD .0952871, MCSE
# .000953), sixth .0759403, equal-tailed 95% interval [.547312, .9209245],
# HPD 80% interval [.6066106, .8490679], and Pr(unit circle) = 0.9966.

test_that("Bayesian manual 069 bayesvarstable: eigenvalue stability diagnostics match manual", {
  res <- run_manual_example(
    c(
      'use "lutkepohl2.dta", clear',
      "tsset qtr",
      "bayes, rseed(17) nomodelsummary: ///",
      "  var dln_inv dln_inc dln_consump if qtr>=tq(1961q2) & qtr<=tq(1978q4)",
      "bayes, saving(bvarex1)",
      "bayesvarstable",
      'display "VS_COMP=" r(compsize)',
      'display "VS_MCMCSIZE=" r(mcmcsize)',
      'display "VS_PROB=" r(prob incl)',
      'display "VS_ROWS=" rowsof(r(summary))',
      'display "VS_COLS=" colsof(r(summary))',
      'display "VS_MEAN1=" r(summary)[1,1]',
      'display "VS_SD1=" r(summary)[1,2]',
      'display "VS_MCSE1=" r(summary)[1,3]',
      'display "VS_MED1=" r(summary)[1,4]',
      'display "VS_LO1=" r(summary)[1,5]',
      'display "VS_HI1=" r(summary)[1,6]',
      'display "VS_MEAN6=" r(summary)[6,1]',
      "bayesvarstable, hpd clevel(80)",
      'display "VS_HPD_ROWS=" rowsof(r(summary))',
      'display "VS_HPD_LO1=" r(summary)[1,5]',
      'display "VS_HPD_HI1=" r(summary)[1,6]'
    ),
    data = "lutkepohl2"
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "Sample: 1961q2 thru 1978q4")
  expect_manual_output_match(res, "Number of obs\\s*=\\s*71")
  expect_manual_output_match(res, "Eigenvalue stability condition")
  expect_manual_output_match(res, "Companion matrix size\\s*=\\s*6")
  expect_manual_output_match(res, "MCMC sample size\\s*=\\s*10,?000")
  expect_manual_output_match(res, "Equal-tailed")
  expect_manual_output_match(res, "\\[95% cred\\. interval\\]")
  expect_manual_output_match(res, "Pr\\(eigenvalues lie inside the unit circle\\) =")
  expect_manual_output_match(res, "HPD")
  expect_manual_output_match(res, "\\[80% cred\\. interval\\]")
  expect_manual_output_match(res, "^\\s*1\\s+[.0-9]+")
  expect_manual_output_match(res, "^\\s*6\\s+[.0-9]+")
  expect_equal(manual_num(res, "VS_COMP"), 6)
  expect_equal(manual_num(res, "VS_MCMCSIZE"), 10000)
  expect_equal(manual_num(res, "VS_PROB"), 0.9966, tolerance = 0.01)
  expect_equal(manual_num(res, "VS_ROWS"), 6)
  expect_equal(manual_num(res, "VS_COLS"), 6)
  expect_equal(manual_num(res, "VS_MEAN1"), 0.7295294, tolerance = 0.05)
  expect_equal(manual_num(res, "VS_SD1"), 0.0952871, tolerance = 0.03)
  expect_equal(manual_num(res, "VS_MCSE1"), 0.000953, tolerance = 0.01)
  expect_equal(manual_num(res, "VS_MED1"), 0.7272906, tolerance = 0.05)
  expect_equal(manual_num(res, "VS_LO1"), 0.547312, tolerance = 0.05)
  expect_equal(manual_num(res, "VS_HI1"), 0.9209245, tolerance = 0.05)
  expect_equal(manual_num(res, "VS_MEAN6"), 0.0759403, tolerance = 0.03)
  expect_equal(manual_num(res, "VS_HPD_ROWS"), 6)
  expect_equal(manual_num(res, "VS_HPD_LO1"), 0.6066106, tolerance = 0.05)
  expect_equal(manual_num(res, "VS_HPD_HI1"), 0.8490679, tolerance = 0.05)
})
