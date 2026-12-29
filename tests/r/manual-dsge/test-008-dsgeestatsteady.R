# Stata 19 DSGE Reference Manual — estat steady
# https://www.stata.com/manuals/dsgeestatsteady.pdf
#
# Exercises estat steady default, compact, level(90), r(steady), and rejection after dsge.

test_that("DSGE manual 008 estat steady: compact, default, level(90), and error after dsge", {
  res <- run_manual_example(
    c(
      'use "usmacro2.dta", clear',
      "dsge (y = z) (F.z = {rho}*z, state), nolog",
      "capture estat steady",
      'display "RC_LINEAR=" _rc',
      "matrix param_mat = (0.33, 0.96, 0.025, 0.9, 1)",
      "matrix colnames param_mat = alpha beta delta rho /sd(e.z)",
      "dsgenl (1 = {beta}*(F.c/c)^(-1)*(1+F.r-{delta})) ///",
      "       (r = {alpha}*z*k^({alpha}-1)) ///",
      "       (y = z*k^{alpha}) ///",
      "       (F.k = y - c + (1-{delta})*k) ///",
      "       (ln(F.z) = {rho}*ln(z)) ///",
      "       , observed(y) unobserved(c r) exostate(z) endostate(k) ///",
      "         from(param_mat) solve noidencheck",
      'display "CMP_BEGIN"',
      "estat steady, compact",
      'display "RSTEADY=" rowsof(r(steady)) "x" colsof(r(steady))',
      'display "DEF_BEGIN"',
      "estat steady, level(90)",
      'display "EST_BEGIN"',
      "constraint 1 _b[alpha] = 0.33",
      "constraint 2 _b[beta]  = 0.99",
      "constraint 3 _b[delta] = 0.025",
      "constraint 4 _b[chi]   = 2",
      "dsgenl (1/c = {beta}*(1/F.c)*(1+F.r-{delta})) ///",
      "       ({chi}*h = w/c) ///",
      "       (y   = c + i) ///",
      "       (y   = z*k^{alpha}*h^(1-{alpha})) ///",
      "       (r   = {alpha}*y/k) ///",
      "       (w   = (1-{alpha})*y/h) ///",
      "       (F.k = i + (1-{delta})*k) ///",
      "       (ln(F.z) = {rho}*ln(z)) ///",
      "       , observed(y) unobserved(c i r w h) exostate(z) endostate(k) constraint(1/4) nolog",
      "estat steady"
    ),
    data = "usmacro2"
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_true(manual_num(res, "RC_LINEAR") > 0)

  cmp <- manual_section(res, "CMP_BEGIN", "RSTEADY=")
  expect_manual_output_match(cmp, "Location of model steady-state")
  expect_manual_row_approx(cmp, "^\\s*k\\s+", 10.88, tol = 0.02)
  expect_manual_row_approx(cmp, "^\\s*z\\s+", 1.00, tol = 1e-4)
  expect_manual_row_approx(cmp, "^\\s*c\\s+", 1.93, tol = 0.02)
  expect_manual_row_approx(cmp, "^\\s*r\\s+", 0.07, tol = 0.01)
  expect_manual_row_approx(cmp, "^\\s*y\\s+", 2.20, tol = 0.02)
  expect_equal(manual_tag(res, "RSTEADY"), "1x5")

  def <- manual_section(res, "DEF_BEGIN", "EST_BEGIN")
  expect_manual_output_match(def, "\\[90% conf\\. interval\\]")

  est <- manual_section(res, "EST_BEGIN")
  expect_manual_row_approx(est, "^\\s*k\\s+", 18.75991, tol = 1e-3)
  expect_manual_row_approx(est, "^\\s*z\\s+", 1, tol = 1e-4)
  expect_manual_row_approx(est, "^\\s*c\\s+", 1.526432, tol = 1e-3)
  expect_manual_row_approx(est, "^\\s*i\\s+", 0.4689977, tol = 1e-3)
  expect_manual_row_approx(est, "^\\s*r\\s+", 0.035101, tol = 1e-3)
  expect_manual_row_approx(est, "^\\s*w\\s+", 2.02027, tol = 1e-3)
  expect_manual_row_approx(est, "^\\s*h\\s+", 0.6617621, tol = 1e-3)
  expect_manual_row_approx(est, "^\\s*y\\s+", 1.99543, tol = 1e-3)
})
