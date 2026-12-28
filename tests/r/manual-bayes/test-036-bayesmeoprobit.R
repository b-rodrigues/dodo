# Stata 19 Bayesian Analysis Reference Manual — bayesmeoprobit
# https://www.stata.com/manuals/bayesbayesmeoprobit.pdf
#
# Quick start:
#   bayes: meoprobit y x1 x2 || id:
#
# The manual's quick start uses generic variables y, x1, x2 (and, where
# relevant, id, z, z1, z2 or survival-time variables).  The deterministic
# fixture is built by manual_bayes_sim_do() so the command can be tested
# without a Stata Press dataset.

test_that("Bayesian manual 036 bayesmeoprobit: quick start fit matches manual layout", {
  res <- run_manual_example(
    c(
    manual_bayes_sim_do(),
    "drop y",
    "rename yord y",
    "bayes: meoprobit y x1 x2 || id:",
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
  expect_equal(manual_tag(res, "E_CMD"), "meoprobit")
  expect_manual_output_match(res, "Priors:")
  expect_manual_output_match(res, "normal\\(0,10000\\)")
  expect_manual_output_match(res, "Note: Default priors are used for model parameters\\.")
  expect_manual_bayes_param_row(res, "^\\s*x1\\s+")
  expect_equal(manual_num(res, "E_N"), 120)
  expect_equal(manual_num(res, "E_MCMCSIZE"), 10000)
  expect_equal(manual_num(res, "E_BURNIN"), 2500)
  expect_equal(manual_num(res, "E_NCHAINS"), 1)
  expect_equal(manual_num(res, "E_CLEVEL"), 95)
  expect_manual_output_match(res, "Group variable:\\s*id")
  expect_manual_output_match(res, "Number of groups\\s*=\\s*20")
  expect_manual_output_match(res, "\\bU0:sigma2\\b")
  expect_manual_output_match(res, "\\bcut1\\b")
  expect_manual_output_match(res, "Multilevel structure")
  expect_manual_output_match(res, "\\{U0\\}")
})

