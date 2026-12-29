# Stata 19 DSGE Reference Manual — Intro 4f: Including an observed exogenous variable
# https://www.stata.com/manuals/dsgeintro4f.pdf

test_that("DSGE manual 022 Intro 4f: observed exogenous variable (1973q2 thru 2015q4)", {
  res <- run_manual_example(
    c(
      'use "usmacro2.dta", clear',
      "dsge (x = F.x - (r - F.p - g), unobserved) ///",
      "     (r = 1/{beta}*p + u) ///",
      "     (p = {beta}*F.p + {kappa}*x + {psi}*es) ///",
      "     (e = es) ///",
      "     (F.u = {rho_u}*u, state) ///",
      "     (F.g = {rho_g}*g, state) ///",
      "     (F.es = {rho_e}*es, state)",
      'display "LL=" %16.10g e(ll)',
      'display "N=" e(N)'
    ),
    data = "usmacro2"
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "Sample:\\s+1973q2\\s+thru\\s+2015q4")
  expect_equal(manual_num(res, "N"), 171)
  expect_manual_num_approx(res, "LL", -1172.0364, tol = 5e-3)
  expect_manual_row_approx(res, "^\\s*beta\\s+", c(0.5106726, 0.102212), tol = 1e-3)
  expect_manual_row_approx(res, "^\\s*kappa\\s+", c(0.0901559, 0.0334259), tol = 1e-3)
  expect_manual_row_approx(res, "^\\s*psi\\s+", c(0.01373, 0.0037684), tol = 1e-3)
  expect_manual_row_approx(res, "^\\s*rho_u\\s+", c(0.7789342, 0.0473941), tol = 1e-3)
  expect_manual_row_approx(res, "^\\s*rho_g\\s+", c(0.9597848, 0.0206192), tol = 1e-3)
  expect_manual_row_approx(res, "^\\s*rho_e\\s+", c(0.2372213, 0.0742225), tol = 1e-3)
  expect_manual_row_approx(res, "^\\s*sd\\(e\\.u\\)\\s+", c(2.206083, 0.3465985), tol = 1e-2)
  expect_manual_row_approx(res, "^\\s*sd\\(e\\.g\\)\\s+", c(0.7039306, 0.1545726), tol = 1e-2)
  expect_manual_row_approx(res, "^\\s*sd\\(e\\.es\\)\\s+", c(10.48932, 0.5671985), tol = 0.05)
})
