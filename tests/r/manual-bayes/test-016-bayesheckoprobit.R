# Stata 19 Bayesian Analysis Reference Manual — bayesheckoprobit
# https://www.stata.com/manuals/bayesbayesheckoprobit.pdf
#
# Quick start:
#   bayes: heckoprobit y x1 x2, select(z1 z2)
#
# The manual's quick start uses generic variables y, x1, x2 (and, where
# relevant, id, z, z1, z2 or survival-time variables).  The deterministic
# fixture is built by manual_bayes_sim_do() so the command can be tested
# without a Stata Press dataset.

test_that("Bayesian manual 016 bayesheckoprobit: quick start fit matches manual layout", {
  res <- run_manual_example(
    c(
    manual_bayes_sim_do(),
    "drop y",
    "rename yheckord y",
    "bayes: heckoprobit y x1 x2, select(z1 z2)",
    'display "E_CMD=" e(cmd)',
    "display \"E_N=\" e(N)",
    "display \"E_MCMCSIZE=\" e(mcmcsize)",
    "display \"E_BURNIN=\" e(burnin)",
    "display \"E_NCHAINS=\" e(nchains)",
    "display \"E_CLEVEL=\" e(clevel)"
    )
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_bayes_fit_header(res, n_obs = 120)
  expect_manual_output_match(res, "Bayesian")
  expect_equal(manual_tag(res, "E_CMD"), "heckoprobit")
  expect_manual_output_match(res, "Priors:")
  expect_manual_output_match(res, "normal\\(0,10000\\)")
  expect_manual_output_match(res, "Note: Default priors are used for model parameters\\.")
  expect_manual_bayes_param_row(res, "^\\s*x1\\s+")
  expect_manual_output_match(res, "\\bselect\\b")
  expect_manual_bayes_param_row(res, "^\\s*z1\\s+")
  expect_manual_bayes_param_row(res, "^\\s*/?cut1\\s+")
  expect_manual_bayes_param_row(res, "^\\s*athrho\\s+")
  expect_equal(manual_num(res, "E_N"), 120)
  expect_equal(manual_num(res, "E_MCMCSIZE"), 10000)
  expect_equal(manual_num(res, "E_BURNIN"), 2500)
  expect_equal(manual_num(res, "E_NCHAINS"), 1)
  expect_equal(manual_num(res, "E_CLEVEL"), 95)
})

