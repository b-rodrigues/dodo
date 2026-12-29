# Stata 19 DSGE Reference Manual — Intro 3d: Nonlinear New Keynesian model
# https://www.stata.com/manuals/dsgeintro3d.pdf

test_that("DSGE manual 014 Intro 3d: nonlinear NK, constraints invariance, estimates table", {
  res <- run_manual_example(
    c(
      'use "usmacro2.dta", clear',
      "constraint 1 _b[theta]=5",
      "constraint 2 _b[beta]=0.96",
      'display "T5_BEGIN"',
      "dsgenl (1 = {beta}*(x/F.x)*(1/z)*(r/F.p)) ///",
      "       ({theta}-1 + {phi}*(p -1)*p = {theta}*x + {phi}*{beta}*(F.p-1)*F.p) ///",
      "       (({beta})*r = (p)^({psi=2})*m) ///",
      "       (ln(F.m) = {rhom}*ln(m)) ///",
      "       (ln(F.z) = {rhoz}*ln(z)), ///",
      "       exostate(z m) unobserved(x) observed(p r) ///",
      "       constraint(1 2) nolog",
      'display "T5_LL=" %16.10g e(ll)',
      'display "T5_NLCOM_BEGIN"',
      "nlcom (_b[theta] - 1)/_b[phi]",
      'display "T5_POL_BEGIN"',
      "estat policy",
      'display "T5_TRANS_BEGIN"',
      "estat transition",
      "irf set nlex1irf, replace",
      "irf create irf1, replace",
      "irf graph irf, impulse(m z) response(x p r) byopts(yrescale)",
      'graph export "intro3d_irf.svg", replace',
      "dsgenl",
      "estimates store theta5",
      "constraint 3 _b[theta]=2",
      'display "T2_BEGIN"',
      "dsgenl (1 = {beta}*(x/F.x)*(1/z)*(r/F.p)) ///",
      "       ({theta}-1 + {phi}*(p -1)*p = {theta}*x + {phi}*{beta}*(F.p-1)*F.p) ///",
      "       (({beta})*r = (p)^({psi=2})*m) ///",
      "       (ln(F.m) = {rhom}*ln(m)) ///",
      "       (ln(F.z) = {rhoz}*ln(z)), ///",
      "       exostate(z m) unobserved(x) observed(p r) ///",
      "       constraint(2 3) nolog",
      'display "T2_LL=" %16.10g e(ll)',
      "estimates store theta2",
      'display "TAB_BEGIN"',
      "estimates table theta5 theta2, b(%9.4f) stats(ll)",
      "estimates restore theta5",
      'display "R5_NLCOM_BEGIN"',
      "nlcom (_b[theta]-1) / _b[phi]",
      "estimates restore theta2",
      'display "R2_NLCOM_BEGIN"',
      "nlcom (_b[theta]-1) / _b[phi]",
      'display "R2_POL_BEGIN"',
      "estat policy"
    ),
    data = "usmacro2"
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_num_approx(res, "T5_LL", -753.57131, tol = 1e-3)
  expect_manual_num_approx(res, "T2_LL", -753.57131, tol = 1e-3)

  t5 <- manual_section(res, "T5_BEGIN", "T5_NLCOM_BEGIN")
  expect_manual_row_approx(t5, "^\\s*phi\\s+", c(47.07939, 15.9416), tol = 0.05)
  expect_manual_row_approx(t5, "^\\s*psi\\s+", c(1.943008, 0.2957895), tol = 1e-2)
  expect_manual_row_approx(t5, "^\\s*rhom\\s+", c(0.7005489, 0.0452605), tol = 1e-3)
  expect_manual_row_approx(t5, "^\\s*rhoz\\s+", c(0.9545255, 0.0186424), tol = 1e-3)
  expect_manual_row_approx(t5, "^\\s*sd\\(e\\.z\\)\\s+", c(0.5689908, 0.0982979), tol = 1e-2)
  expect_manual_row_approx(t5, "^\\s*sd\\(e\\.m\\)\\s+", c(2.318208, 0.3047461), tol = 1e-2)

  t5nl <- manual_section(res, "T5_NLCOM_BEGIN", "T5_POL_BEGIN")
  expect_manual_row_approx(t5nl, "^\\s*_nl_1\\s+", c(0.0849629, 0.0287694), tol = 1e-3)

  t5pol <- manual_section(res, "T5_POL_BEGIN", "T5_TRANS_BEGIN")
  expect_manual_row_approx(t5pol, "^\\s*z\\s+", c(0.952921, 0.4813967), tol = 1e-2)
  expect_manual_row_approx(t5pol, "^\\s*m\\s+", c(-1.608216, 0.405057), tol = 1e-2)
  expect_manual_row_approx(t5pol, "^\\s*m\\s+", c(-0.4172515, 0.0393611), tol = 1e-3)

  t5tr <- manual_section(res, "T5_TRANS_BEGIN", "T2_BEGIN")
  expect_manual_row_approx(t5tr, "^\\s*z\\s+", c(0.9545255, 0.0186424), tol = 1e-3)
  expect_manual_row_approx(t5tr, "^\\s*m\\s+", c(0.7005489, 0.0452605), tol = 1e-3)

  t2 <- manual_section(res, "T2_BEGIN", "TAB_BEGIN")
  expect_manual_row_approx(t2, "^\\s*phi\\s+", c(11.76979, 3.985337), tol = 0.05)

  tab <- manual_section(res, "TAB_BEGIN", "R5_NLCOM_BEGIN")
  expect_manual_output_match(tab, "theta5\\s+theta2")
  expect_manual_row_approx(tab, "^\\s*phi\\s+", c(47.0794, 11.7698), tol = 0.05)
  expect_manual_row_approx(tab, "^\\s*ll\\s+", c(-753.5713, -753.5713), tol = 1e-2)

  r5nl <- manual_section(res, "R5_NLCOM_BEGIN", "R2_NLCOM_BEGIN")
  expect_manual_row_approx(r5nl, "^\\s*_nl_1\\s+", c(0.0849629, 0.0287694), tol = 1e-3)
  r2nl <- manual_section(res, "R2_NLCOM_BEGIN", "R2_POL_BEGIN")
  expect_manual_row_approx(r2nl, "^\\s*_nl_1\\s+", c(0.0849629, 0.0287694), tol = 1e-3)
  r2pol <- manual_section(res, "R2_POL_BEGIN")
  expect_manual_row_approx(r2pol, "^\\s*z\\s+", c(0.9529193, 0.481392), tol = 1e-2)
  expect_manual_row_approx(r2pol, "^\\s*m\\s+", c(-1.608214, 0.4050521), tol = 1e-2)
  expect_manual_row_approx(r2pol, "^\\s*m\\s+", c(-0.4172521, 0.0393609), tol = 1e-3)

  expect_manual_plot_saved(res, "intro3d_irf.svg")
})
