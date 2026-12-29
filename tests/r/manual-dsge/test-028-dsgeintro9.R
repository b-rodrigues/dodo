# Stata 19 DSGE Reference Manual — Intro 9: Bayesian estimation
# https://www.stata.com/manuals/dsgeintro9.pdf

test_that("DSGE manual 028 Intro 9: Bayesian AR(1) DSGE, priors, twoway function, bayesgraph", {
  res <- run_manual_example(
    c(
      'use "usmacro2.dta", clear',
      'display "MLE_BEGIN"',
      "dsge (y = z) (F.z = {rho}*z, state), nolog",
      'display "MLE_LL=" %16.10g e(ll)',
      'display "UNIF_BEGIN"',
      "bayes, rseed(17) prior({rho}, uniform(-1,1)): dsge (y=z) (F.z={rho}*z, state)",
      'display "PRIOR_BEGIN"',
      "twoway function y = betaden(50, 50, x)",
      'graph export "intro9_prior.svg", replace',
      'display "BETA_BEGIN"',
      "bayes, rseed(17) prior({rho}, beta(50,50)): dsge (y=z) (F.z={rho}*z, state)",
      "bayesgraph diagnostics {rho}",
      'graph export "intro9_diag.svg", replace'
    ),
    data = "usmacro2"
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)

  mle <- manual_section(res, "MLE_BEGIN", "UNIF_BEGIN")
  expect_manual_num_approx(res, "MLE_LL", -639.18399, tol = 1e-3)
  expect_manual_row_approx(mle, "^\\s*rho\\s+", c(0.3392504, 0.0608551), tol = 1e-3)
  expect_manual_row_approx(mle, "^\\s*sd\\(e\\.z\\)\\s+", c(3.321503, 0.1503577), tol = 1e-2)

  # Uninformative uniform(-1,1) posterior mean closely matches MLE (allowing MC error for Dodo's MT64 AMH stream)
  unif <- manual_section(res, "UNIF_BEGIN", "PRIOR_BEGIN")
  expect_manual_output_match(unif, "Bayesian linear DSGE model")
  expect_manual_output_match(unif, "\\{rho\\} ~ uniform\\(-1,\\s*1\\)")
  expect_manual_output_match(unif, "\\{sd\\(e\\.z\\)\\} ~ igamma\\(\\.01,\\s*\\.01\\)")
  expect_manual_row_approx(unif, "^\\s*rho\\s+", c(0.3385195, 0.0611807), tol = 0.04)
  expect_manual_row_approx(unif, "^\\s*sd\\(e\\.z\\)\\s+", c(3.33619, 0.1564792), tol = 0.15)

  # Informative beta(50,50) prior pulls posterior mean toward 0.5 (~0.437)
  beta <- manual_section(res, "BETA_BEGIN")
  expect_manual_output_match(beta, "\\{rho\\} ~ beta\\(50,\\s*50\\)")
  expect_manual_row_approx(beta, "^\\s*rho\\s+", c(0.437131, 0.0373697), tol = 0.04)
  expect_manual_row_approx(beta, "^\\s*sd\\(e\\.z\\)\\s+", c(3.35469, 0.1570423), tol = 0.15)

  expect_manual_plot_saved(res, "intro9_prior.svg")
  expect_manual_plot_saved(res, "intro9_diag.svg")
  expect_manual_plots_distinct(res, c("intro9_prior.svg", "intro9_diag.svg"))
})
