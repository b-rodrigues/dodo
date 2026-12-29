# Stata 19 DSGE Reference Manual — Intro 9b: Bayesian estimation of stochastic growth model
# https://www.stata.com/manuals/dsgeintro9b.pdf

test_that("DSGE manual 030 Intro 9b: Bayesian stochastic growth dsgenl and bayesirf", {
  res <- run_manual_example(
    c(
      'use "usmacro2.dta", clear',
      'display "FIT_BEGIN"',
      "bayes, prior({beta}, beta( 95,   5)) ///",
      "       prior({delta}, beta( 40, 860)) ///",
      "       prior({alpha}, beta(360, 590)) ///",
      "       prior({rhoz}, beta( 80, 20)) dots rseed(17) : ///",
      "       dsgenl (1 = {beta}*(c/F.c)*(1 + F.r - {delta})) ///",
      "              (y = z*k^({alpha})) ///",
      "              (r = {alpha}*y/k) ///",
      "              (F.k = y - c + (1-{delta})*k) ///",
      "              (ln(F.z) = {rhoz}*ln(z)), ///",
      "              exostate(z) endostate(k) observed(y) unobserved(c r)",
      'display "ESS_BEGIN"',
      "bayesstats ess",
      "bayesgraph diagnostics {rhoz}",
      'graph export "intro9b_diag_rhoz.svg", replace',
      'bayesgraph kdensity {alpha}, addplot(function Prior = betaden(360, 590, x), legend(on label(1 "Posterior")))',
      'graph export "intro9b_kd_alpha.svg", replace',
      'bayesgraph kdensity {rhoz}, addplot(function Prior = betaden(80, 20, x), legend(on label(1 "Posterior")))',
      'graph export "intro9b_kd_rhoz.svg", replace',
      'bayesgraph kdensity {beta}, addplot(function Prior = betaden(95, 5, x), legend(on label(1 "Posterior")))',
      'graph export "intro9b_kd_beta.svg", replace',
      'bayesgraph kdensity {delta}, addplot(function Prior = betaden(40, 860, x), legend(on label(1 "Posterior")))',
      'graph export "intro9b_kd_delta.svg", replace',
      "bayes, saving(bayes_dsgenl_sim, replace)",
      "bayesirf set rbcmodel",
      "bayesirf create model1, step(20)",
      "bayesirf graph irf, impulse(z) byopts(yrescale)",
      'graph export "intro9b_irf.svg", replace'
    ),
    data = "usmacro2"
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)

  fit <- manual_section(res, "FIT_BEGIN", "ESS_BEGIN")
  expect_manual_output_match(fit, "Bayesian first-order DSGE model")
  expect_manual_output_match(fit, "Number of obs\\s*=\\s*244")
  expect_manual_row_approx(fit, "^\\s*beta\\s+", 0.9696788, tol = 0.06)
  expect_manual_row_approx(fit, "^\\s*delta\\s+", 0.0412205, tol = 0.02)
  expect_manual_row_approx(fit, "^\\s*alpha\\s+", 0.3790517, tol = 0.05)
  expect_manual_row_approx(fit, "^\\s*rhoz\\s+", 0.6178456, tol = 0.10)
  expect_manual_row_approx(fit, "^\\s*sd\\(e\\.z\\)\\s+", 3.54923, tol = 0.50)

  ess <- manual_section(res, "ESS_BEGIN")
  expect_manual_output_match(ess, "Efficiency summaries")

  expect_true(file.exists(file.path(res$workdir, "bayes_dsgenl_sim.dta")))
  expect_manual_plot_saved(res, "intro9b_diag_rhoz.svg")
  expect_manual_plot_saved(res, "intro9b_kd_alpha.svg")
  expect_manual_plot_saved(res, "intro9b_kd_rhoz.svg")
  expect_manual_plot_saved(res, "intro9b_kd_beta.svg")
  expect_manual_plot_saved(res, "intro9b_kd_delta.svg")
  expect_manual_plot_saved(res, "intro9b_irf.svg")
})
