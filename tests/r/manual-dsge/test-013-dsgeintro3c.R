# Stata 19 DSGE Reference Manual — Intro 3c: Financial frictions model
# https://www.stata.com/manuals/dsgeintro3c.pdf

test_that("DSGE manual 013 Intro 3c: financial frictions DSGE, policy matrix, and IRF", {
  res <- run_manual_example(
    c(
      'use "usmacro2.dta", clear',
      "constraint 1 _b[beta]=0.96",
      "dsge (p = {beta}*F.p + {kappa}*x) ///",
      "     (x = F.x - (i - F.p - g), unobserved) ///",
      "     (i = {chi}*r + e) ///",
      "     (r = {psi}*p + u) ///",
      "     (F.e = {rhoe}*e, state) ///",
      "     (F.u = {rhou}*u, state) ///",
      "     (F.g = {rhoz}*g, state), ///",
      "     from(psi=2 chi=0.8) constraint(1)",
      'display "LL=" %16.10g e(ll)',
      'display "N=" e(N)',
      'display "POL_BEGIN"',
      "estat policy",
      "irf set finirf",
      "irf create param1",
      "irf graph irf, irf(param1) impulse(e) response(e x p i r) byopts(yrescale)",
      'graph export "intro3c_irf.svg", replace'
    ),
    data = "usmacro2"
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_equal(manual_num(res, "N"), 244)
  expect_manual_num_approx(res, "LL", -882.13195, tol = 5e-3)
  expect_manual_row_approx(res, "^\\s*kappa\\s+", c(0.0503257, 0.0184939), tol = 1e-3)
  expect_manual_row_approx(res, "^\\s*chi\\s+", c(0.9067394, 0.1249768), tol = 5e-3)
  expect_manual_row_approx(res, "^\\s*psi\\s+", c(6.332377, 2.567617), tol = 0.05)
  expect_manual_row_approx(res, "^\\s*rhoe\\s+", c(0.8478222, 0.0301221), tol = 1e-3)
  expect_manual_row_approx(res, "^\\s*rhou\\s+", c(0.815346, 0.033254), tol = 1e-3)
  expect_manual_row_approx(res, "^\\s*rhoz\\s+", c(0.9861866, 0.0099767), tol = 1e-3)
  expect_manual_row_approx(res, "^\\s*sd\\(e\\.e\\)\\s+", c(0.8857071, 0.1343023), tol = 1e-2)
  expect_manual_row_approx(res, "^\\s*sd\\(e\\.u\\)\\s+", c(7.160717, 2.933797), tol = 0.1)
  expect_manual_row_approx(res, "^\\s*sd\\(e\\.g\\)\\s+", c(0.3911862, 0.0358352), tol = 1e-2)

  pol <- manual_section(res, "POL_BEGIN")
  expect_manual_row_approx(pol, "^\\s*e\\s+", c(-0.1832608, 0.0740949), tol = 5e-3)
  expect_manual_row_approx(pol, "^\\s*u\\s+", c(-0.1584194, 0.0641353), tol = 5e-3)
  expect_manual_row_approx(pol, "^\\s*g\\s+", c(0.2096327, 0.1003828), tol = 5e-3)
  expect_manual_row_approx(pol, "^\\s*e\\s+", c(-1.160476, 0.1361174), tol = 1e-2)
  expect_manual_row_approx(pol, "^\\s*g\\s+", c(1.327473, 0.222489), tol = 2e-2)

  expect_manual_output_match(res, "file finirf\\.irf created")
  expect_manual_output_match(res, "file finirf\\.irf now active")
  expect_manual_output_match(res, "file finirf\\.irf updated")
  expect_manual_plot_saved(res, "intro3c_irf.svg")
})
