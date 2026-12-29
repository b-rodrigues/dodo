# Stata 19 DSGE Reference Manual — dsge
# https://www.stata.com/manuals/dsgedsge.pdf
#
# Command reference test: linear DSGE syntax, options, replay, error codes,
# and documented e() / r() stored results contract.

test_that("DSGE manual 001 dsge: linear estimation, options, replay, and stored results", {
  res <- run_manual_example(
    c(
      'use "usmacro2.dta", clear',
      "constraint 1 _b[beta]=0.96",
      "dsge (p = {beta}*F.p + {kappa}*x) ///",
      "     (x = F.x - (r - F.p - g), unobserved) ///",
      "     (r = {psi}*p + u) ///",
      "     (F.u = {rhou}*u, state) ///",
      "     (F.g = {rhog}*g, state), ///",
      "     from(psi=1.5) constraint(1) nolog level(90)",
      'display "E_CMD=" e(cmd)',
      'display "E_DEPVAR=" e(depvar)',
      'display "E_STATE=" e(state)',
      'display "E_CONTROL=" e(control)',
      'display "E_OBSERVED=" e(observed)',
      'display "E_TVAR=" e(tvar)',
      'display "E_TMINS=" e(tmins)',
      'display "E_TMAXS=" e(tmaxs)',
      'display "E_VCE=" e(vce)',
      'display "E_IDENCHECK=" e(idencheck)',
      'display "E_PROPERTIES=" e(properties)',
      'display "E_N=" e(N)',
      'display "E_K=" e(k)',
      'display "E_K_EQ=" e(k_eq)',
      'display "E_K_DV=" e(k_dv)',
      'display "E_K_STATE=" e(k_state)',
      'display "E_K_CONTROL=" e(k_control)',
      'display "E_K_SHOCK=" e(k_shock)',
      'display "E_K_OBSERVED=" e(k_observed)',
      'display "E_K_STABLE=" e(k_stable)',
      'display "E_LL=" %16.10g e(ll)',
      'display "E_RANK=" e(rank)',
      'display "E_CONVERGED=" e(converged)',
      'display "E_RC=" e(rc)',
      'display "E_TMIN=" e(tmin)',
      'display "E_TMAX=" e(tmax)',
      'display "HAS_B=" rowsof(e(b)) "x" colsof(e(b))',
      'display "HAS_V=" rowsof(e(V)) "x" colsof(e(V))',
      'display "HAS_VMB=" rowsof(e(V_modelbased)) "x" colsof(e(V_modelbased))',
      'display "HAS_POLICY=" rowsof(e(policy)) "x" colsof(e(policy))',
      'display "HAS_TRANS=" rowsof(e(transition)) "x" colsof(e(transition))',
      'display "HAS_SHOCK=" rowsof(e(shock_coeff)) "x" colsof(e(shock_coeff))',
      'display "HAS_EIG=" rowsof(e(eigenvalues)) "x" colsof(e(eigenvalues))',
      'display "HAS_CNS=" rowsof(e(Cns)) "x" colsof(e(Cns))',
      'display "HAS_RTABLE=" rowsof(r(table)) "x" colsof(r(table))',
      'display "REPLAY_BEGIN"',
      "dsge, coeflegend",
      'display "ROBUST_BEGIN"',
      "dsge (p = {beta}*F.p + {kappa}*x) ///",
      "     (x = F.x - (r - F.p - g), unobserved) ///",
      "     (r = {psi}*p + u) ///",
      "     (F.u = {rhou}*u, state) ///",
      "     (F.g = {rhog}*g, state), ///",
      "     from(psi=1.5) constraint(1) vce(robust) nolog",
      'display "ROBUST_VCE=" e(vce)',
      'display "NODEMEAN_BEGIN"',
      "dsge (y = z) (F.z = {rho}*z, state), nodemean nolog",
      'display "NODEMEAN_LL=" %16.10g e(ll)',
      'display "DM_BEGIN"',
      "dsge (y = z) (F.z = {rho}*z, state), nolog",
      'display "DM_LL=" %16.10g e(ll)'
    ),
    data = "usmacro2"
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "DSGE model")
  expect_manual_output_match(res, "Sample:\\s+1955q1\\s+thru\\s+2015q4")
  expect_manual_output_match(res, "Number of obs\\s+=\\s+244")
  expect_manual_output_match(res, "\\[90% conf\\. interval\\]")
  expect_equal(manual_tag(res, "E_CMD"), "dsge")
  expect_equal(manual_tag(res, "E_DEPVAR"), "p r")
  expect_equal(manual_tag(res, "E_STATE"), "u g")
  expect_equal(manual_tag(res, "E_CONTROL"), "p x r")
  expect_equal(manual_tag(res, "E_OBSERVED"), "p r")
  expect_equal(manual_tag(res, "E_TVAR"), "dateq")
  expect_equal(manual_tag(res, "E_TMINS"), "1955q1")
  expect_equal(manual_tag(res, "E_TMAXS"), "2015q4")
  expect_equal(manual_tag(res, "E_VCE"), "oim")
  expect_equal(manual_tag(res, "E_IDENCHECK"), "passed")
  expect_equal(manual_tag(res, "E_PROPERTIES"), "b V")
  expect_equal(manual_num(res, "E_N"), 244)
  expect_equal(manual_num(res, "E_K"), 7)
  expect_equal(manual_num(res, "E_K_EQ"), 3)
  expect_equal(manual_num(res, "E_K_DV"), 2)
  expect_equal(manual_num(res, "E_K_STATE"), 2)
  expect_equal(manual_num(res, "E_K_CONTROL"), 3)
  expect_equal(manual_num(res, "E_K_SHOCK"), 2)
  expect_equal(manual_num(res, "E_K_OBSERVED"), 2)
  expect_equal(manual_num(res, "E_K_STABLE"), 2)
  expect_manual_num_approx(res, "E_LL", -753.57131, tol = 1e-3)
  expect_equal(manual_num(res, "E_RANK"), 6)
  expect_equal(manual_num(res, "E_CONVERGED"), 1)
  expect_equal(manual_num(res, "E_RC"), 0)
  expect_equal(manual_tag(res, "HAS_B"), "1x7")
  expect_equal(manual_tag(res, "HAS_V"), "7x7")
  expect_equal(manual_tag(res, "HAS_VMB"), "7x7")
  expect_equal(manual_tag(res, "HAS_POLICY"), "3x2")
  expect_equal(manual_tag(res, "HAS_TRANS"), "2x2")
  expect_equal(manual_tag(res, "HAS_SHOCK"), "2x2")
  expect_equal(manual_tag(res, "HAS_EIG"), "1x5")
  expect_equal(manual_tag(res, "HAS_CNS"), "1x8")
  expect_true(is.finite(manual_num(res, "E_TMIN")))
  expect_true(is.finite(manual_num(res, "E_TMAX")))
  expect_true(grepl("^9x7$", manual_tag(res, "HAS_RTABLE")))

  replay <- manual_section(res, "REPLAY_BEGIN", "ROBUST_BEGIN")
  expect_manual_output_match(replay, "Legend")
  expect_manual_output_match(replay, "_b\\[kappa\\]")

  robust <- manual_section(res, "ROBUST_BEGIN", "NODEMEAN_BEGIN")
  expect_manual_output_match(robust, "Robust")
  expect_manual_output_match(robust, "Std\\. err\\.")
  expect_equal(manual_tag(res, "ROBUST_VCE"), "robust")

  expect_manual_num_approx(res, "DM_LL", -639.18399, tol = 1e-3)
  expect_true(is.finite(manual_num(res, "NODEMEAN_LL")))
  expect_true(manual_num(res, "NODEMEAN_LL") < manual_num(res, "DM_LL"))
})

test_that("DSGE manual 001 dsge: rejects missing tsset, invalid TS ops, and shock mismatch", {
  res <- run_manual_example(
    c(
      'use "usmacro2.dta", clear',
      "capture dsge (y = L.y + z) (F.z = {rho}*z, state)",
      'display "RC_LAG=" _rc',
      "capture dsge (y = z) (F.z = {rho}*z, state noshock)",
      'display "RC_SHOCK=" _rc',
      "tsset, clear",
      "capture dsge (y = z) (F.z = {rho}*z, state)",
      'display "RC_NOTSSET=" _rc'
    ),
    data = "usmacro2"
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_equal(manual_num(res, "RC_LAG"), 198)
  expect_equal(manual_num(res, "RC_SHOCK"), 498)
  expect_true(manual_num(res, "RC_NOTSSET") > 0)
})
