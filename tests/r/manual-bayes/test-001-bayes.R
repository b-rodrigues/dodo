# Stata 19 Bayesian Analysis Reference Manual — bayes
# https://www.stata.com/manuals/bayesbayes.pdf
#
# Example 1: Bayesian simple linear regression
#   use womenwage, clear
#   set seed 15
#   bayes: regress wage age
# The manual reports posterior means .4008591 for age, 5.969069 for _cons,
# and 90.76252 for sigma2, and stores e(prefix)=bayes.

test_that("Bayesian manual 001 bayes: prefix fit and stored results match manual", {
  res <- run_manual_example(
    c(
      'use "womenwage.dta", clear',
      "set seed 15",
      "bayes: regress wage age",
      'display "B_PREFIX=" e(prefix)',
      'display "B_CMD=" e(cmd)',
      'display "B_CMDNAMENAME=" e(cmdname)',
      'display "B_COMMAND=" e(command)',
      'display "B_PRIORSIGMA=" e(priorsigma)',
      'display "B_PRIORSHAPE=" e(priorshape)',
      'display "B_PRIORSCALE=" e(priorscale)',
      'display "B_BLOCKSIZE=" e(blocksize)',
      'display "B_N=" e(N)',
      'display "B_MCMCSIZE=" e(mcmcsize)',
      'display "B_BURNIN=" e(burnin)',
      'display "B_CLEVEL=" e(clevel)'
    ),
    data = "womenwage"
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_bayes_fit_header(res, n_obs = 488)
  expect_manual_output_match(res, "Bayesian linear regression")
  expect_manual_output_match(res, "wage ~ regress\\(xb_wage,\\{sigma2\\}\\)")
  expect_manual_output_match(res, "\\{wage:age _cons\\} ~ normal\\(0,10000\\)")
  expect_manual_output_match(res, "\\{sigma2\\} ~ igamma\\((?:0?\\.01),\\s*(?:0?\\.01)\\)")
  expect_manual_output_match(res, "Note: Default priors are used for model parameters\\.")
  expect_manual_bayes_mean(res, "^\\s*age\\s+", 0.4008591, 0.0595579)
  expect_manual_bayes_mean(res, "^\\s*_cons\\s+", 5.969069, 1.737247)
  expect_manual_bayes_mean(res, "^\\s*sigma2\\s+", 90.76252, 5.891887)
  expect_equal(manual_tag(res, "B_PREFIX"), "bayes")
  expect_equal(manual_tag(res, "B_CMD"), "regress")
  expect_equal(manual_tag(res, "B_CMDNAMENAME"), "regress")
  expect_equal(manual_tag(res, "B_COMMAND"), "regress wage age")
  expect_equal(manual_num(res, "B_PRIORSIGMA"), 100)
  expect_equal(manual_num(res, "B_PRIORSHAPE"), 0.01)
  expect_equal(manual_num(res, "B_PRIORSCALE"), 0.01)
  expect_equal(manual_num(res, "B_BLOCKSIZE"), 50)
  expect_equal(manual_num(res, "B_N"), 488)
  expect_equal(manual_num(res, "B_MCMCSIZE"), 10000)
  expect_equal(manual_num(res, "B_BURNIN"), 2500)
  expect_equal(manual_num(res, "B_CLEVEL"), 95)
})
