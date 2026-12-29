# Stata 19 Bayesian Analysis Reference Manual — bayesmvreg
# https://www.stata.com/manuals/bayesbayesmvreg.pdf
#
# Quick start:
#   bayes: mvreg y1 y2 = x1 x2
#
# The manual's quick start uses generic variables y, x1, x2 (and, where
# relevant, id, z, z1, z2 or survival-time variables).  The deterministic
# fixture is built by manual_bayes_sim_do() so the command can be tested
# without a Stata Press dataset.

test_that("Bayesian manual 046 bayesmvreg: quick start fit matches manual layout", {
  res <- run_manual_example(
    c(
    manual_bayes_sim_do(),
    "rename y y1",
    "bayes: mvreg y1 y2 = x1 x2",
    'display "E_CMD=" e(cmd)',
    "display \"E_N=\" e(N)",
    "display \"E_MCMCSIZE=\" e(mcmcsize)",
    "display \"E_BURNIN=\" e(burnin)",
    "display \"E_NCHAINS=\" e(nchains)",
    "display \"E_CLEVEL=\" e(clevel)"
    )
  )

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_bayes_fit_header(res, n_obs = 120)
  expect_manual_output_match(res, "Bayesian")
  expect_equal(manual_tag(res, "E_CMD"), "mvreg")
  expect_manual_output_match(res, "Priors:")
  expect_manual_output_match(res, "normal\\(0,10000\\)")
  expect_manual_output_match(res, "Note: Default priors are used for model parameters\\.")
  expect_manual_bayes_param_row(res, "^\\s*x1\\s+", occurrence = 1L)
  expect_manual_bayes_param_row(res, "^\\s*x1\\s+", occurrence = 2L)
  expect_equal(length(manual_all_row_numbers(res, "^\\s*x1\\s+", min_cols = 6L)), 2L)
  expect_equal(manual_num(res, "E_N"), 120)
  expect_equal(manual_num(res, "E_MCMCSIZE"), 10000)
  expect_equal(manual_num(res, "E_BURNIN"), 2500)
  expect_equal(manual_num(res, "E_NCHAINS"), 1)
  expect_equal(manual_num(res, "E_CLEVEL"), 95)
  expect_manual_output_match(res, "\\{y1:")
  expect_manual_output_match(res, "\\{y2:")
  expect_manual_output_match(res, "Sigma_[0-9]_[0-9]")
})

