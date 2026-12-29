# Stata 19 DSGE Reference Manual — Intro 6: Identification
# https://www.stata.com/manuals/dsgeintro6.pdf

test_that("DSGE manual 025 Intro 6: Iskrev identification failure and constraint fix", {
  res <- run_manual_example(
    c(
      'use "usmacro2.dta", clear',
      "capture noisily dsge (p = {beta}*F.p + {kappa}*y) ///",
      "                     (y = F.y -{gamma}*(r - F.p - {rhoz}*z), unobserved) ///",
      "                     (r = (1/{beta})*p + u) ///",
      "                     (F.u = {rhou}*u, state) ///",
      "                     (F.z = {rhoz}*z, state)",
      'display "ID_RC=" _rc',
      "constraint 2 _b[gamma]=1",
      'display "FIXED_BEGIN"',
      "dsge (p = {beta}*F.p + {kappa}*y) ///",
      "     (y = F.y -{gamma}*(r - F.p - {rhoz}*z), unobserved) ///",
      "     (r = (1/{beta})*p + u) ///",
      "     (F.u = {rhou}*u, state) ///",
      "     (F.z = {rhoz}*z, state), ///",
      "     constraint(2)",
      'display "LL=" %16.10g e(ll)'
    ),
    data = "usmacro2"
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_equal(manual_num(res, "ID_RC"), 498)
  expect_manual_output_match(res, "identification failure at starting values")
  expect_manual_output_match(res, "\\{kappa\\}")
  expect_manual_output_match(res, "\\{gamma\\}")

  fx <- manual_section(res, "FIXED_BEGIN")
  expect_manual_num_approx(res, "LL", -753.57131, tol = 5e-3)
  expect_manual_row_approx(fx, "^\\s*beta\\s+", c(0.5146687, 0.0783489), tol = 1e-3)
  expect_manual_row_approx(fx, "^\\s*kappa\\s+", c(0.1659038, 0.0474064), tol = 1e-3)
  expect_manual_row_approx(fx, "^\\s*rhoz\\s+", c(0.9545255, 0.0186424), tol = 1e-3)
  expect_manual_row_approx(fx, "^\\s*rhou\\s+", c(0.7005496, 0.0452601), tol = 1e-3)
  expect_manual_row_approx(fx, "^\\s*sd\\(e\\.u\\)\\s+", c(2.318197, 0.3047421), tol = 1e-2)
  expect_manual_row_approx(fx, "^\\s*sd\\(e\\.z\\)\\s+", c(0.650711, 0.1123848), tol = 1e-2)
})
