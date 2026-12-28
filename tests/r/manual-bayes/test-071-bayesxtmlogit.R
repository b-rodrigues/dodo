# Stata 19 Bayesian Analysis Reference Manual — bayes: xtmlogit
# https://www.stata.com/manuals/bayesbayesxtmlogit.pdf
#
# Example 1: random-effects multinomial logit model for employment status
#   use estatus, clear
#   xtset id
#   bayes, rseed(17) mcmcsize(1000):
#       xtmlogit estatus i.hhchild age hhincome i.hhsigno i.bwinner
# The manual reports 4,761 observations, 800 groups, base outcome Employed,
# posterior mean .8864246 for var_U1 and .7769171 for var_U2.

test_that("Bayesian manual 071 bayesxtmlogit: random-effects multinomial logit matches manual", {
  res <- run_manual_example(
    c(
      'use "estatus.dta", clear',
      "xtset id",
      "bayes, rseed(17) mcmcsize(1000): ///",
      "  xtmlogit estatus i.hhchild age hhincome i.hhsigno i.bwinner",
      'display "XTM_N=" e(N)',
      'display "XTM_MCMCSIZE=" e(mcmcsize)',
      'display "XTM_BURNIN=" e(burnin)',
      'display "XTM_NCHAINS=" e(nchains)',
      'display "XTM_CLEVEL=" e(clevel)'
    ),
    data = "estatus"
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_bayes_fit_header(
    res, n_obs = "4,761", iterations = "3,500", burnin = "2,500", sample = "1,000"
  )
  expect_manual_output_match(res, "Gibbs sampling is used for variance components")
  expect_manual_output_match(res, "Bayesian RE multinomial logistic regression")
  expect_manual_output_match(res, "Group variable: id")
  expect_manual_output_match(res, "Number of groups\\s*=\\s*800")
  expect_manual_output_match(res, "Base outcome: Employed")
  expect_manual_output_match(res, "Number of obs\\s*=\\s*4,761")
  expect_manual_output_match(res, "estatus ~ mlogit\\(xb_Out_of_labor_force,xb_Unemployed\\)")
  expect_manual_output_match(res, "Out_of_lab~e")
  expect_manual_output_match(res, "^\\s*Unemployed\\s*(?:[|│]\\s*)?$")
  expect_manual_bayes_mean(res, "^\\s*age\\s+", -0.002879, 0.0055965, rel_sd = 0.5, occurrence = 1L)
  expect_manual_bayes_mean(res, "^\\s*hhincome\\s+", -0.0042843, 0.0018489, rel_sd = 0.5, occurrence = 1L)
  expect_manual_bayes_mean(res, "^\\s*age\\s+", 0.0092687, 0.0075203, rel_sd = 0.5, occurrence = 2L)
  expect_manual_bayes_mean(res, "^\\s*hhincome\\s+", -0.0293463, 0.0030542, rel_sd = 0.25, occurrence = 2L)
  expect_equal(length(manual_all_row_numbers(res, "^\\s*age\\s+", min_cols = 6L)), 2L)
  expect_equal(length(manual_all_row_numbers(res, "^\\s*hhincome\\s+", min_cols = 6L)), 2L)
  expect_manual_bayes_mean(res, "^\\s*var_U1\\s+", 0.8864246, 0.0884571)
  expect_manual_bayes_mean(res, "^\\s*var_U2\\s+", 0.7769171, 0.1137603)
  expect_manual_output_match(res, "Note: Default priors are used for model parameters\\.")
  expect_equal(manual_num(res, "XTM_N"), 4761)
  expect_equal(manual_num(res, "XTM_MCMCSIZE"), 1000)
  expect_equal(manual_num(res, "XTM_BURNIN"), 2500)
  expect_equal(manual_num(res, "XTM_NCHAINS"), 1)
  expect_equal(manual_num(res, "XTM_CLEVEL"), 95)
})
