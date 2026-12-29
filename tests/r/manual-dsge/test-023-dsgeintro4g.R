# Stata 19 DSGE Reference Manual — Intro 4g: Correlated state variables
# https://www.stata.com/manuals/dsgeintro4g.pdf

test_that("DSGE manual 023 Intro 4g: correlated state variables", {
  res <- run_manual_example(
    c(
      'use "usmacro2.dta", clear',
      "dsge (y = F.y + {alpha}*p + g) ///",
      "     (p = z) ///",
      "     (F.g = {rho_g}*g + {rho_gz}*z, state) ///",
      "     (F.z = {rho_z}*z, state)",
      'display "LL=" %16.10g e(ll)',
      'display "N=" e(N)'
    ),
    data = "usmacro2"
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_equal(manual_num(res, "N"), 244)
  expect_manual_num_approx(res, "LL", -1017.1592, tol = 5e-3)
  expect_manual_row_approx(res, "^\\s*alpha\\s+", c(-0.1130024, 0.1554398), tol = 5e-3)
  expect_manual_row_approx(res, "^\\s*rho_g\\s+", c(0.3357768, 0.0610763), tol = 1e-3)
  expect_manual_row_approx(res, "^\\s*rho_gz\\s+", c(0.0443504, 0.09013), tol = 5e-3)
  expect_manual_row_approx(res, "^\\s*rho_z\\s+", c(0.8626564, 0.0319007), tol = 1e-3)
  expect_manual_row_approx(res, "^\\s*sd\\(e\\.g\\)\\s+", c(2.184806, 0.2241106), tol = 1e-2)
  expect_manual_row_approx(res, "^\\s*sd\\(e\\.z\\)\\s+", c(1.146947, 0.0519234), tol = 1e-2)
})
