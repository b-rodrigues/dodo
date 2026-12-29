# Stata 19 Bayesian Analysis Reference Manual — bayesmprobit
# https://www.stata.com/manuals/bayesbayesmprobit.pdf
#
# Quick start:
#   bayes: mprobit y x1 x2
#
# The manual's quick start uses generic variables y, x1, x2 (and, where
# relevant, id, z, z1, z2 or survival-time variables).  The deterministic
# fixture is built by manual_bayes_sim_do() so the command can be tested
# without a Stata Press dataset.

test_that("Bayesian manual 045 bayesmprobit: quick start fit matches manual layout", {
  res <- run_manual_example(
    c(
    manual_bayes_sim_do(),
    "drop y",
    "rename yord y",
    "bayes: mprobit y x1 x2",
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
  expect_equal(manual_tag(res, "E_CMD"), "mprobit")
  expect_manual_output_match(res, "Priors:")
  expect_manual_output_match(res, "normal\\(0,10000\\)")
  expect_manual_output_match(res, "Note: Default priors are used for model parameters\\.")
  expect_manual_bayes_param_row(res, "^\\s*x1\\s+", occurrence = 1L)
  expect_manual_bayes_param_row(res, "^\\s*x1\\s+", occurrence = 2L)
  expect_manual_bayes_param_row(res, "^\\s*x1\\s+", occurrence = 3L)
  expect_equal(length(manual_all_row_numbers(res, "^\\s*x1\\s+", min_cols = 6L)), 3L)
  expect_equal(manual_num(res, "E_N"), 120)
  expect_equal(manual_num(res, "E_MCMCSIZE"), 10000)
  expect_equal(manual_num(res, "E_BURNIN"), 2500)
  expect_equal(manual_num(res, "E_NCHAINS"), 1)
  expect_equal(manual_num(res, "E_CLEVEL"), 95)
  expect_manual_output_match(res, "Base outcome:")
  expect_manual_output_match(res, "\\{2:")
  expect_manual_output_match(res, "\\{3:")
  expect_manual_output_match(res, "\\{4:")
})

