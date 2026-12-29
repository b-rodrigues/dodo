# Stata 19 DSGE Reference Manual — Intro 4c: Including a lag of a state variable
# https://www.stata.com/manuals/dsgeintro4c.pdf

test_that("DSGE manual 019 Intro 4c: AR(2) lagged state variable", {
  res <- run_manual_example(
    c(
      'use "usmacro2.dta", clear',
      "dsge (p    = {beta}*F.p + {kappa}*y) ///",
      "     (y    = F.y - (r - F.p - z), unobserved) ///",
      "     (r    = (1/{beta})*p + u) ///",
      "     (F.u = {rhou}*u, state) ///",
      "     (F.z = {rhoz1}*z + {rhoz2}*Lz, state) ///",
      "     (F.Lz = z, state noshock)",
      'display "LL=" %16.10g e(ll)',
      'display "N=" e(N)'
    ),
    data = "usmacro2"
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_equal(manual_num(res, "N"), 244)
  expect_manual_num_approx(res, "LL", -753.07788, tol = 5e-3)
  expect_manual_row_approx(res, "^\\s*beta\\s+", c(0.5154869, 0.0770491), tol = 1e-3)
  expect_manual_row_approx(res, "^\\s*kappa\\s+", c(0.1662432, 0.0468473), tol = 1e-3)
  expect_manual_row_approx(res, "^\\s*rhou\\s+", c(0.6979872, 0.0452071), tol = 1e-3)
  expect_manual_row_approx(res, "^\\s*rhoz1\\s+", c(0.6735503, 0.2666048), tol = 5e-3)
  expect_manual_row_approx(res, "^\\s*rhoz2\\s+", c(0.2709982, 0.2564615), tol = 5e-3)
  expect_manual_row_approx(res, "^\\s*sd\\(e\\.u\\)\\s+", c(2.315264, 0.2992174), tol = 1e-2)
  expect_manual_row_approx(res, "^\\s*sd\\(e\\.z\\)\\s+", c(0.7720659, 0.1716228), tol = 1e-2)
})
