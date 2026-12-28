# Stata 19 Bayesian Analysis Reference Manual — bayesstats ppvalues
# https://www.stata.com/manuals/bayesbayesstatsppvalues.pdf
#
# Example 1: PPPs for simple test statistics (company output data)
#   use coutput, clear
#   bayesmh output =
#       ({alpha}+({beta1}*labor^{lambda}+{beta2}*capital^{lambda})^(1/{lambda})),
#       likelihood(normal({sig2}))
#       prior({alpha beta1 beta2}, normal(0,100))
#       prior({lambda}, exp(1)) prior({sig2}, igamma(0.1,0.1))
#       init({alpha beta1 beta2 lambda} 1)
#       saving(coutput_mcmc) mcmcsize(5000) rseed(16)
#   bayespredict (mean:@mean({_resid})) (var:@variance({_resid})),
#       saving(coutput_pred) rseed(16)
#   bayesstats ppvalues {mean} using coutput_pred
#   bayesstats ppvalues {var} using coutput_pred
# The manual reports mean: Mean -.00007, SD .0177143, E(T_obs) .0000147,
# P(T>=T_obs) .4978; var: Mean .038952, SD .0073444, E(T_obs) .03694,
# P(T>=T_obs) .5762.

test_that("Bayesian manual 059 bayesstatsppvalues: posterior predictive summaries match manual", {
  res <- run_manual_example(
    c(
      'use "coutput.dta", clear',
      "bayesmh output = ///",
      "  ({alpha}+({beta1}*labor^{lambda}+{beta2}*capital^{lambda})^(1/{lambda})), ///",
      "  likelihood(normal({sig2})) ///",
      "  prior({alpha beta1 beta2}, normal(0,100)) ///",
      "  prior({lambda}, exp(1)) prior({sig2}, igamma(0.1,0.1)) ///",
      "  init({alpha beta1 beta2 lambda} 1) saving(coutput_mcmc) ///",
      "  mcmcsize(5000) rseed(16)",
      "bayespredict (mean:@mean({_resid})) (var:@variance({_resid})), ///",
      "  saving(coutput_pred) rseed(16)",
      "bayesstats ppvalues {mean} using coutput_pred",
      'display "PP_MCMCSIZE=" r(mcmcsize)',
      'display "PP_NCHAINS=" r(nchains)',
      'display "PP_ROWS=" rowsof(r(summary))',
      'display "PP_COLS=" colsof(r(summary))',
      'display "PP_NAMES=" r(names)',
      'display "PP_MEAN=" r(summary)[1,1]',
      'display "PP_SD=" r(summary)[1,2]',
      'display "PP_EOBS=" r(summary)[1,3]',
      'display "PP_PPP=" r(summary)[1,4]',
      "bayesstats ppvalues {var} using coutput_pred",
      'display "PP2_ROWS=" rowsof(r(summary))',
      'display "PP2_NAMES=" r(names)',
      'display "PP2_MEAN=" r(summary)[1,1]',
      'display "PP2_SD=" r(summary)[1,2]',
      'display "PP2_EOBS=" r(summary)[1,3]',
      'display "PP2_PPP=" r(summary)[1,4]'
    ),
    data = "coutput"
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_bayes_fit_header(
    res, n_obs = 123, iterations = "7,500", burnin = "2,500", sample = "5,000"
  )
  expect_manual_output_match(res, "Computing predictions")
  expect_manual_output_match(res, "Posterior predictive summary")
  expect_manual_output_match(res, "MCMC sample size =\\s+5,000")
  expect_manual_output_match(res, "T\\s+Mean\\s+Std\\. dev\\.\\s+E\\(T_obs\\)\\s+P\\(T>=T_obs\\)")
  expect_manual_output_match(res, "^\\s*mean\\s+[-.0-9]+")
  expect_manual_output_match(res, "^\\s*var\\s+[-.0-9]+")
  expect_manual_output_match(res, "P\\(T>=T_obs\\) close to 0 or 1 indicates lack of fit")
  expect_equal(manual_num(res, "PP_MCMCSIZE"), 5000)
  expect_equal(manual_num(res, "PP_NCHAINS"), 1)
  expect_equal(manual_num(res, "PP_ROWS"), 1)
  expect_equal(manual_num(res, "PP_COLS"), 4)
  expect_true(grepl("mean", manual_tag(res, "PP_NAMES")))
  expect_equal(manual_num(res, "PP_MEAN"), -0.00007, tolerance = 0.005)
  expect_equal(manual_num(res, "PP_SD"), 0.0177143, tolerance = 0.003)
  expect_equal(manual_num(res, "PP_EOBS"), 0.0000147, tolerance = 0.005)
  expect_equal(manual_num(res, "PP_PPP"), 0.4978, tolerance = 0.05)
  expect_equal(manual_num(res, "PP2_ROWS"), 1)
  expect_true(grepl("var", manual_tag(res, "PP2_NAMES")))
  expect_equal(manual_num(res, "PP2_MEAN"), 0.038952, tolerance = 0.005)
  expect_equal(manual_num(res, "PP2_SD"), 0.0073444, tolerance = 0.002)
  expect_equal(manual_num(res, "PP2_EOBS"), 0.03694, tolerance = 0.005)
  expect_equal(manual_num(res, "PP2_PPP"), 0.5762, tolerance = 0.05)
})
