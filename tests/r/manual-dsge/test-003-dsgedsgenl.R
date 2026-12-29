# Stata 19 DSGE Reference Manual — dsgenl
# https://www.stata.com/manuals/dsgedsgenl.pdf
#
# Command reference test: nonlinear DSGE syntax, required options,
# linearapprox, steadytolerance(), steadyinit(), replay, and e() contract.

test_that("DSGE manual 003 dsgenl: nonlinear estimation and stored results contract", {
  res <- run_manual_example(
    c(
      'use "usmacro2.dta", clear',
      "constraint 1 _b[theta]=5",
      "constraint 2 _b[beta]=0.96",
      "dsgenl (1 = {beta}*(x/F.x)*(1/z)*(r/F.p)) ///",
      "       ({theta}-1 + {phi}*(p -1)*p = {theta}*x + {phi}*{beta}*(F.p-1)*F.p) ///",
      "       (({beta})*r = (p)^({psi=2})*m) ///",
      "       (ln(F.m) = {rhom}*ln(m)) ///",
      "       (ln(F.z) = {rhoz}*ln(z)), ///",
      "       exostate(z m) unobserved(x) observed(p r) ///",
      "       constraint(1 2) nolog steadytolerance(1e-17)",
      'display "E_CMD=" e(cmd)',
      'display "E_DEPVAR=" e(depvar)',
      'display "E_STATE=" e(state)',
      'display "E_SHOCK=" e(shock)',
      'display "E_CONTROL=" e(control)',
      'display "E_OBSERVED=" e(observed)',
      'display "E_TITLE=" e(title)',
      'display "E_N=" e(N)',
      'display "E_K=" e(k)',
      'display "E_K_STATE=" e(k_state)',
      'display "E_K_CONTROL=" e(k_control)',
      'display "E_K_SHOCK=" e(k_shock)',
      'display "E_K_OBSERVED=" e(k_observed)',
      'display "E_K_STABLE=" e(k_stable)',
      'display "E_LL=" %16.10g e(ll)',
      'display "E_IDENCHECK=" e(idencheck)',
      'display "E_PROPERTIES=" e(properties)',
      'display "HAS_STEADY=" rowsof(e(steady)) "x" colsof(e(steady))',
      'display "HAS_POLICY=" rowsof(e(policy)) "x" colsof(e(policy))',
      'display "HAS_TRANS=" rowsof(e(transition)) "x" colsof(e(transition))',
      'display "HAS_SHOCK=" rowsof(e(shock_coeff)) "x" colsof(e(shock_coeff))',
      'display "HAS_EIG=" rowsof(e(eigenvalues)) "x" colsof(e(eigenvalues))',
      'display "REPLAY_BEGIN"',
      "dsgenl"
    ),
    data = "usmacro2"
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "First-order DSGE model")
  expect_manual_output_match(res, "Sample:\\s+1955q1\\s+thru\\s+2015q4")
  expect_manual_output_match(res, "Number of obs\\s+=\\s+244")
  expect_equal(manual_tag(res, "E_CMD"), "dsgenl")
  expect_equal(manual_tag(res, "E_DEPVAR"), "p r")
  expect_equal(manual_tag(res, "E_STATE"), "z m")
  expect_equal(manual_tag(res, "E_SHOCK"), "z m")
  expect_equal(manual_tag(res, "E_CONTROL"), "x p r")
  expect_equal(manual_tag(res, "E_OBSERVED"), "p r")
  expect_equal(manual_num(res, "E_N"), 244)
  expect_equal(manual_num(res, "E_K"), 8)
  expect_equal(manual_num(res, "E_K_STATE"), 2)
  expect_equal(manual_num(res, "E_K_CONTROL"), 3)
  expect_equal(manual_num(res, "E_K_SHOCK"), 2)
  expect_equal(manual_num(res, "E_K_OBSERVED"), 2)
  expect_equal(manual_num(res, "E_K_STABLE"), 2)
  expect_manual_num_approx(res, "E_LL", -753.57131, tol = 1e-3)
  expect_equal(manual_tag(res, "E_IDENCHECK"), "passed")
  expect_equal(manual_tag(res, "E_PROPERTIES"), "b V")
  expect_equal(manual_tag(res, "HAS_STEADY"), "1x5")
  expect_equal(manual_tag(res, "HAS_POLICY"), "3x2")
  expect_equal(manual_tag(res, "HAS_TRANS"), "2x2")
  expect_equal(manual_tag(res, "HAS_SHOCK"), "2x2")
  expect_equal(manual_tag(res, "HAS_EIG"), "1x5")

  replay <- manual_section(res, "REPLAY_BEGIN")
  expect_manual_output_match(replay, "First-order DSGE model")
  expect_manual_row_approx(replay, "^\\s*phi\\s+", c(47.07939, 15.9416), tol = 0.05)
})

test_that("DSGE manual 003 dsgenl: requires observed() and exostate() and accepts steadyinit()", {
  res <- run_manual_example(
    c(
      'use "usmacro2.dta", clear',
      "capture dsgenl (y = z) (ln(F.z) = {rho}*ln(z)), exostate(z)",
      'display "RC_NOOBS=" _rc',
      "capture dsgenl (y = z) (ln(F.z) = {rho}*ln(z)), observed(y)",
      'display "RC_NOEXO=" _rc',
      "matrix sinit = (10.5, 1, 1.9, 0.07, 2.2)",
      "matrix param_mat = (0.33, 0.96, 0.025, 0.9, 1)",
      "matrix colnames param_mat = alpha beta delta rho /sd(e.z)",
      "dsgenl (1 = {beta}*(F.c/c)^(-1)*(1+F.r-{delta})) ///",
      "       (r = {alpha}*z*k^({alpha}-1)) ///",
      "       (y = z*k^{alpha}) ///",
      "       (F.k = y - c + (1-{delta})*k) ///",
      "       (ln(F.z) = {rho}*ln(z)) ///",
      "       , observed(y) unobserved(c r) exostate(z) endostate(k) ///",
      "         from(param_mat) steadyinit(sinit) solve noidencheck linearapprox",
      'display "LIN_LL=" %16.10g e(ll)'
    ),
    data = "usmacro2"
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_equal(manual_num(res, "RC_NOOBS"), 198)
  expect_equal(manual_num(res, "RC_NOEXO"), 198)
  expect_manual_num_approx(res, "LIN_LL", -808.47167, tol = 1e-2)
})
