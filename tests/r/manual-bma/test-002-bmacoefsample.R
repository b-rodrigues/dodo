# Stata 19 Bayesian Model Averaging Reference Manual — bmacoefsample
# https://www.stata.com/manuals/bmabmacoefsample.pdf
#
# The entry has no worked example of its own; the manual points to examples 5,
# 16, and 19 of bmaregress. Example 5 of bmaregress (credible intervals):
#   use performance, clear
#   bmaregress rating complaints-advance
#   bmaregress, saving(bmadata_enum)
#   bmacoefsample, rseed(18)
#   bayesstats summary
#   bayesstats summary {complaints} {learning}, hpd
#
# We save during estimation and add saving(bmacoef) to bmacoefsample so the
# test also exercises the documented saving() behavior without changing the
# seeded posterior draws.

test_that("BMA manual 002 bmacoefsample: posterior coefficient samples match manual", {
  res <- run_manual_example(
    c(
      'use "performance.dta", clear',
      "bmaregress rating complaints-advance, saving(bmadata_enum)",
      "bmacoefsample, saving(bmacoef) rseed(18)",
      'display "C_CMD2=" e(cmd2)',
      'display "C_MCMCSIZE2=" %16.12g e(mcmcsize2)',
      'display "C_FILENAME=" e(filename)',
      'display "C_DTA_SAVED=" fileexists("bmacoef.dta")',
      'display "C_MODEL_DTA_SAVED=" fileexists("bmadata_enum.dta")',
      'display "EQUALTAIL_BEGIN"',
      "bayesstats summary",
      'display "HPD_BEGIN"',
      "bayesstats summary {complaints} {learning}, hpd"
    ),
    data = "performance"
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "Simulation \\(10000\\)")
  expect_manual_output_match(res, "file bmacoef\\.dta saved")

  equal_tail <- manual_section(res, "EQUALTAIL_BEGIN", "HPD_BEGIN")
  expect_manual_output_match(equal_tail, "Posterior summary statistics\\s+MCMC sample size = 10,000")
  expect_manual_output_match(equal_tail, "Equal-tailed")
  expect_manual_output_match(equal_tail, "\\[95% cred\\. interval\\]")
  expect_manual_row_approx(
    equal_tail, "^\\s*complaints\\s+",
    c(0.7046698, 0.1224187, 0.001224, 0.7098586, 0.4528384, 0.9331236),
    tol = c(0.01, 0.01, 0.003, 0.05, 0.05, 0.05),
    label = "bmacoefsample complaints"
  )
  expect_manual_row_approx(
    equal_tail, "^\\s*learning\\s+",
    c(0.0601684, 0.1283288, 0.001288, 0, 0, 0.4350166),
    tol = c(0.01, 0.01, 0.003, 0.05, 0.05, 0.05),
    label = "bmacoefsample learning"
  )
  expect_manual_row_approx(
    equal_tail, "^\\s*sigma2\\s+",
    c(52.113, 14.80086, 0.148009, 49.78668, 30.43213, 87.38376),
    tol = c(0.5, 0.5, 0.05, 0.5, 0.5, 0.5),
    label = "bmacoefsample sigma2"
  )
  expect_manual_row_approx(
    equal_tail, "^\\s*g\\s+",
    c(36, 0, 0, 36, 36, 36),
    tol = c(1e-6, 1e-6, 1e-6, 1e-6, 1e-6, 1e-6),
    label = "bmacoefsample g"
  )

  hpd <- manual_section(res, "HPD_BEGIN")
  expect_manual_output_match(hpd, "Posterior summary statistics\\s+MCMC sample size = 10,000")
  expect_manual_output_match(hpd, "HPD")
  expect_manual_row_approx(
    hpd, "^\\s*complaints\\s+",
    c(0.7046698, 0.1224187, 0.001224, 0.7098586, 0.4584306, 0.9362436),
    tol = c(0.01, 0.01, 0.003, 0.05, 0.05, 0.05),
    label = "bmacoefsample HPD complaints"
  )
  expect_manual_row_approx(
    hpd, "^\\s*learning\\s+",
    c(0.0601684, 0.1283288, 0.001288, 0, 0, 0.3942063),
    tol = c(0.01, 0.01, 0.003, 0.05, 0.05, 0.05),
    label = "bmacoefsample HPD learning"
  )
  expect_equal(manual_tag(res, "C_CMD2"), "bmacoefsample")
  expect_equal(manual_num(res, "C_MCMCSIZE2"), 10000)
  expect_equal(manual_tag(res, "C_FILENAME"), "bmacoef.dta")
  expect_equal(manual_num(res, "C_DTA_SAVED"), 1)
  expect_equal(manual_num(res, "C_MODEL_DTA_SAVED"), 1)
})
