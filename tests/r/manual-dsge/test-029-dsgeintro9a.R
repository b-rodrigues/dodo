# Stata 19 DSGE Reference Manual — Intro 9a: Bayesian estimation of a New Keynesian model
# https://www.stata.com/manuals/dsgeintro9a.pdf
#
# Note: in the manual PDF page 5, `bayesgraph kdensity {psi}, ... legend(on label(1 "Posterior"))`
# is missing one trailing closing parenthesis; we include the balanced closing parenthesis here.

test_that("DSGE manual 029 Intro 9a: Bayesian NK DSGE, diagnostics, blocking, and bayesirf", {
  res <- run_manual_example(
    c(
      'use "usmacro2.dta", clear',
      'display "FIT1_BEGIN"',
      "bayes, prior({beta}, beta(95, 5)) ///",
      "       prior({kappa}, beta(30, 70)) ///",
      "       prior({psi},   beta(67, 33)) ///",
      "       prior({rhou}, beta(75, 20)) ///",
      "       prior({rhog}, beta(75, 20)) ///",
      "       rseed(17) : ///",
      "       dsge (p   = {beta}*F.p + {kappa}*x) ///",
      "            (x   = F.x - (r - F.p - g)   , unobserved) ///",
      "            (r   = 1/{psi}*p + u) ///",
      "            (F.u = {rhou}*u, state) ///",
      "            (F.g = {rhog}*g, state)",
      'display "ESS1_BEGIN"',
      "bayesstats ess",
      'display "SUM_BEGIN"',
      "bayesstats summary (1/{psi})",
      "bayesgraph diagnostics (1/{psi})",
      'graph export "intro9a_diag_invpsi.svg", replace',
      'bayesgraph kdensity {kappa}, addplot(function Prior = betaden(30,70, x), legend(on label(1 "Posterior")))',
      'graph export "intro9a_kd_kappa.svg", replace',
      'bayesgraph kdensity {beta}, addplot(function Prior = betaden(95, 5, x), legend(on label(1 "Posterior")))',
      'graph export "intro9a_kd_beta.svg", replace',
      'bayesgraph kdensity {psi}, addplot(function Prior = betaden(67, 33, x), legend(on label(1 "Posterior")))',
      'graph export "intro9a_kd_psi.svg", replace',
      "bayesgraph kdensity _all, byparm",
      'graph export "intro9a_kd_all.svg", replace',
      'display "FIT2_BEGIN"',
      "bayes, prior({beta}, beta(95, 5)) ///",
      "       prior({kappa}, beta(30, 70)) ///",
      "       prior({psi},   beta(67, 33)) ///",
      "       prior({rhou}, beta(70, 20)) ///",
      "       prior({rhog}, beta(70, 20)) ///",
      "       rseed(17) ///",
      "       block({kappa}) block({rhou}) block({sd(e.u)}) ///",
      "       mcmcsize(20000) dots : ///",
      "       dsge (p   = {beta}*F.p + {kappa}*x) ///",
      "            (x   = F.x - (r - F.p - g)   , unobserved) ///",
      "            (r   = 1/{psi}*p + u) ///",
      "            (F.u = {rhou}*u, state) ///",
      "            (F.g = {rhog}*g, state)",
      'display "ESS2_BEGIN"',
      "bayesstats ess",
      "bayes, saving(bdsge_nksim, replace)",
      "bayesirf set bayesirf.irf",
      "bayesirf create nkmodel",
      "bayesirf graph irf, impulse(g) response(x p r g) byopts(yrescale)",
      'graph export "intro9a_irf.svg", replace'
    ),
    data = "usmacro2"
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)

  f1 <- manual_section(res, "FIT1_BEGIN", "ESS1_BEGIN")
  expect_manual_output_match(f1, "Bayesian linear DSGE model")
  expect_manual_output_match(f1, "Number of obs\\s*=\\s*244")
  # Realistic MC tolerances around Stata 19 posterior means (different internal AMH proposal tuning)
  expect_manual_row_approx(f1, "^\\s*beta\\s+", 0.9330586, tol = 0.08)
  expect_manual_row_approx(f1, "^\\s*kappa\\s+", 0.150112, tol = 0.08)
  expect_manual_row_approx(f1, "^\\s*psi\\s+", 0.5905049, tol = 0.10)
  expect_manual_row_approx(f1, "^\\s*rhou\\s+", 0.6275518, tol = 0.10)
  expect_manual_row_approx(f1, "^\\s*rhog\\s+", 0.9061189, tol = 0.08)
  expect_manual_row_approx(f1, "^\\s*sd\\(e\\.u\\)\\s+", 2.114667, tol = 0.40)
  expect_manual_row_approx(f1, "^\\s*sd\\(e\\.g\\)\\s+", 0.5579649, tol = 0.25)

  ess1 <- manual_section(res, "ESS1_BEGIN", "SUM_BEGIN")
  expect_manual_output_match(ess1, "Efficiency summaries")

  sm <- manual_section(res, "SUM_BEGIN", "FIT2_BEGIN")
  expect_manual_output_match(sm, "expr1\\s*:\\s*1/\\{psi\\}")
  expect_manual_row_approx(sm, "^\\s*expr1\\s+", 1.701543, tol = 0.30)

  f2 <- manual_section(res, "FIT2_BEGIN", "ESS2_BEGIN")
  expect_manual_output_match(f2, "MCMC sample size\\s*=\\s*20,000")
  expect_manual_row_approx(f2, "^\\s*beta\\s+", 0.9369982, tol = 0.08)
  expect_manual_row_approx(f2, "^\\s*kappa\\s+", 0.1543932, tol = 0.08)
  expect_manual_row_approx(f2, "^\\s*psi\\s+", 0.5912198, tol = 0.10)

  expect_true(file.exists(file.path(res$workdir, "bdsge_nksim.dta")))
  expect_manual_plot_saved(res, "intro9a_diag_invpsi.svg")
  expect_manual_plot_saved(res, "intro9a_kd_kappa.svg")
  expect_manual_plot_saved(res, "intro9a_kd_beta.svg")
  expect_manual_plot_saved(res, "intro9a_kd_psi.svg")
  expect_manual_plot_saved(res, "intro9a_kd_all.svg")
  expect_manual_plot_saved(res, "intro9a_irf.svg")
})
