# Stata 19 DSGE Reference Manual — Intro 7: Convergence problems
# https://www.stata.com/manuals/dsgeintro7.pdf

test_that("DSGE manual 026 Intro 7: inline initials, from(ivalues, copy), and warm-start", {
  res <- run_manual_example(
    c(
      'use "usmacro2.dta", clear',
      'display "EX1_BEGIN"',
      "dsge (p    = {beta=.5}*F.p + {kappa=.2}*y) ///",
      "     (y    = F.y - (r - F.p - z), unobserved) ///",
      "     (r    = (1/{beta})*p + u) ///",
      "     (F.u = {rho_u=.7}*u, state) ///",
      "     (F.z = {rho_z1=.7}*z + {rho_z2=.2}*Lz, state) ///",
      "     (F.Lz = z, state noshock)",
      'display "EX1_LL=" %16.10g e(ll)',
      'display "EX2_BEGIN"',
      "matrix ivalues = (.5, .2, .7, .7, .2, 2.3, .7)",
      "matrix list ivalues",
      "dsge (p    = {beta}*F.p + {kappa}*y) ///",
      "     (y    = F.y - (r - F.p - z), unobserved) ///",
      "     (r    = (1/{beta})*p + u) ///",
      "     (F.u = {rho_u}*u, state) ///",
      "     (F.z = {rho_z1}*z + {rho_z2}*Lz, state) ///",
      "     (F.Lz = z, state noshock), from(ivalues, copy)",
      'display "EX2_LL=" %16.10g e(ll)',
      'display "EX3A_BEGIN"',
      "constraint define 1 _b[beta]   = 0.5",
      "constraint define 2 _b[kappa]  = 0.1",
      "constraint define 3 _b[rho_z2] = 0.01",
      "dsge (p    = {beta}*F.p + {kappa}*y) ///",
      "     (y    = F.y - (r - F.p - z), unobserved) ///",
      "     (r    = (1/{beta})*p + u) ///",
      "     (F.u = {rho_u}*u, state) ///",
      "     (F.z = {rho_z1}*z + {rho_z2}*Lz, state) ///",
      "     (F.Lz = z, state noshock), constraints(1 2 3)",
      'display "EX3A_LL=" %16.10g e(ll)',
      "matrix b = e(b)",
      "matrix list b",
      'display "EX3B_BEGIN"',
      "dsge (p    = {beta}*F.p + {kappa}*y) ///",
      "     (y    = F.y - (r - F.p - z), unobserved) ///",
      "     (r    = (1/{beta})*p + u) ///",
      "     (F.u = {rho_u}*u, state) ///",
      "     (F.z = {rho_z1}*z + {rho_z2}*Lz, state) ///",
      "     (F.Lz = z, state noshock), from(b, copy)",
      'display "EX3B_LL=" %16.10g e(ll)'
    ),
    data = "usmacro2"
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_num_approx(res, "EX1_LL", -753.07788, tol = 5e-3)
  expect_manual_num_approx(res, "EX2_LL", -753.07788, tol = 5e-3)
  expect_manual_num_approx(res, "EX3A_LL", -755.63025, tol = 5e-3)
  expect_manual_num_approx(res, "EX3B_LL", -753.07788, tol = 5e-3)

  ex1 <- manual_section(res, "EX1_BEGIN", "EX2_BEGIN")
  expect_manual_output_match(ex1, "Iteration 0:\\s+Log likelihood\\s*=\\s*-1117\\.6457")
  expect_manual_row_approx(ex1, "^\\s*beta\\s+", c(0.5154873, 0.0770495), tol = 1e-3)
  expect_manual_row_approx(ex1, "^\\s*rho_z1\\s+", c(0.6735472, 0.2665984), tol = 5e-3)

  ex2 <- manual_section(res, "EX2_BEGIN", "EX3A_BEGIN")
  expect_manual_output_match(ex2, "Iteration 0:\\s+Log likelihood\\s*=\\s*-769\\.09431")
  expect_manual_row_approx(ex2, "^\\s*kappa\\s+", c(0.1662423, 0.0468472), tol = 1e-3)

  ex3a <- manual_section(res, "EX3A_BEGIN", "EX3B_BEGIN")
  expect_manual_row_approx(ex3a, "^\\s*rho_u\\s+", c(0.7906612, 0.0102382), tol = 1e-3)
  expect_manual_row_approx(ex3a, "^\\s*rho_z1\\s+", c(0.9440872, 0.0188166), tol = 1e-3)
  expect_manual_row_approx(ex3a, "^\\s*sd\\(e\\.u\\)\\s+", c(2.391372, 0.1083319), tol = 1e-2)
  expect_manual_row_approx(ex3a, "^\\s*sd\\(e\\.z\\)\\s+", c(0.6970129, 0.0731968), tol = 1e-2)

  ex3b <- manual_section(res, "EX3B_BEGIN")
  expect_manual_output_match(ex3b, "Iteration 0:\\s+Log likelihood\\s*=\\s*-755\\.63025")
  expect_manual_row_approx(ex3b, "^\\s*beta\\s+", c(0.5154875, 0.0770492), tol = 1e-3)
})
