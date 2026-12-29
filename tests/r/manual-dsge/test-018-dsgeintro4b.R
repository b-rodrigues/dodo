# Stata 19 DSGE Reference Manual — Intro 4b: Including a lag of a control variable
# https://www.stata.com/manuals/dsgeintro4b.pdf

test_that("DSGE manual 018 Intro 4b: lagged control variable (with lowercase f.p)", {
  res <- run_manual_example(
    c(
      'use "usmacro2.dta", clear',
      "dsge (p = {beta}*F.p + {kappa}*y) ///",
      "     (y = F.y - (r - f.p - {rhoz}*z), unobserved) ///",
      "     (r = {rhor}*lr + (1-{rhor})*((1/{beta})*p + u)) ///",
      "     (F.lr = r, state noshock) ///",
      "     (F.u = {rhou}*u, state) ///",
      "     (F.z = {rhoz}*z, state)",
      'display "LL=" %16.10g e(ll)',
      'display "N=" e(N)'
    ),
    data = "usmacro2"
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_equal(manual_num(res, "N"), 244)
  expect_manual_num_approx(res, "LL", -753.07026, tol = 5e-3)
  expect_manual_row_approx(res, "^\\s*beta\\s+", c(0.5026374, 0.0791864), tol = 1e-3)
  expect_manual_row_approx(res, "^\\s*kappa\\s+", c(0.176019, 0.0511049), tol = 1e-3)
  expect_manual_row_approx(res, "^\\s*rhoz\\s+", c(0.9591408, 0.0181341), tol = 1e-3)
  expect_manual_row_approx(res, "^\\s*rhor\\s+", c(-0.0939027, 0.093966), tol = 1e-3)
  expect_manual_row_approx(res, "^\\s*rhou\\s+", c(0.7094626, 0.0447808), tol = 1e-3)
  expect_manual_row_approx(res, "^\\s*sd\\(e\\.u\\)\\s+", c(2.324309, 0.3236223), tol = 1e-2)
  expect_manual_row_approx(res, "^\\s*sd\\(e\\.z\\)\\s+", c(0.6111535, 0.108498), tol = 1e-2)
})
