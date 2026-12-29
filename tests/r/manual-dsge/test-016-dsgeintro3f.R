# Stata 19 DSGE Reference Manual — Intro 3f: Stochastic growth model
# https://www.stata.com/manuals/dsgeintro3f.pdf

test_that("DSGE manual 016 Intro 3f: log-linear vs linearapprox stochastic growth model", {
  res <- run_manual_example(
    c(
      'use "usmacro2.dta", clear',
      "matrix param_mat = (0.33, 0.96, 0.025, 0.9, 1)",
      "matrix colnames param_mat = alpha beta delta rho /sd(e.z)",
      'display "LOGLIN_BEGIN"',
      "dsgenl (1 = {beta}*(F.c/c)^(-1)*(1+F.r-{delta})) ///",
      "       (r = {alpha}*z*k^({alpha}-1)) ///",
      "       (y = z*k^{alpha}) ///",
      "       (F.k = y - c + (1-{delta})*k) ///",
      "       (ln(F.z) = {rho}*ln(z)) ///",
      "       , observed(y) unobserved(c r) exostate(z) endostate(k) ///",
      "         from(param_mat) solve noidencheck",
      'display "LOGLIN_LL=" %16.10g e(ll)',
      'display "LS_BEGIN"',
      "estat steady, compact",
      'display "LP_BEGIN"',
      "estat policy, compact",
      'display "LT_BEGIN"',
      "estat transition, compact",
      'display "LIN_BEGIN"',
      "dsgenl (1 = {beta}*(F.c/c)^(-1)*(1+F.r-{delta})) ///",
      "       (r = {alpha}*z*k^({alpha}-1)) ///",
      "       (y = z*k^{alpha}) ///",
      "       (F.k = y - c + (1-{delta})*k) ///",
      "       (ln(F.z) = {rho}*ln(z)) ///",
      "       , observed(y) unobserved(c r) exostate(z) endostate(k) ///",
      "         from(param_mat) solve noidencheck linearapprox",
      'display "LIN_LL=" %16.10g e(ll)',
      'display "AS_BEGIN"',
      "estat steady, compact",
      'display "AP_BEGIN"',
      "estat policy, compact",
      'display "AT_BEGIN"',
      "estat transition, compact"
    ),
    data = "usmacro2"
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_num_approx(res, "LOGLIN_LL", -2114.8044, tol = 1e-2)
  expect_manual_num_approx(res, "LIN_LL", -808.47167, tol = 1e-2)

  ls <- manual_section(res, "LS_BEGIN", "LP_BEGIN")
  expect_manual_row_approx(ls, "^\\s*k\\s+", 10.88, tol = 0.02)
  expect_manual_row_approx(ls, "^\\s*z\\s+", 1.00, tol = 1e-4)
  expect_manual_row_approx(ls, "^\\s*c\\s+", 1.93, tol = 0.02)
  expect_manual_row_approx(ls, "^\\s*r\\s+", 0.07, tol = 0.01)
  expect_manual_row_approx(ls, "^\\s*y\\s+", 2.20, tol = 0.02)

  lp <- manual_section(res, "LP_BEGIN", "LT_BEGIN")
  expect_manual_row_approx(lp, "^\\s*c\\s+", c(0.6077069, 0.3431366), tol = 1e-4)
  expect_manual_row_approx(lp, "^\\s*r\\s+", c(-0.67, 1), tol = 1e-4)
  expect_manual_row_approx(lp, "^\\s*y\\s+", c(0.33, 1), tol = 1e-4)

  lt <- manual_section(res, "LT_BEGIN", "LIN_BEGIN")
  expect_manual_row_approx(lt, "^\\s*F1\\.\\s+", c(0.9340903, 0.1412781), tol = 1e-4)
  expect_manual_row_approx(lt, "^\\s*F1\\.\\s+", c(0, 0.9), tol = 1e-4)

  as <- manual_section(res, "AS_BEGIN", "AP_BEGIN")
  expect_manual_row_approx(as, "^\\s*k\\s+", 10.88, tol = 0.02)
  expect_manual_row_approx(as, "^\\s*y\\s+", 2.20, tol = 0.02)

  ap <- manual_section(res, "AP_BEGIN", "AT_BEGIN")
  expect_manual_row_approx(ap, "^\\s*c\\s+", c(0.1075764, 0.6610193), tol = 1e-4)
  expect_manual_row_approx(ap, "^\\s*r\\s+", c(-0.0041045, 0.0666667), tol = 1e-4)
  expect_manual_row_approx(ap, "^\\s*y\\s+", c(0.0666667, 2.198462), tol = 1e-4)

  at <- manual_section(res, "AT_BEGIN")
  expect_manual_row_approx(at, "^\\s*F1\\.\\s+", c(0.9340903, 1.537443), tol = 1e-4)
  expect_manual_row_approx(at, "^\\s*F1\\.\\s+", c(0, 0.9), tol = 1e-4)
})
