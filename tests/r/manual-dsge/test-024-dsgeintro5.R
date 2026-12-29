# Stata 19 DSGE Reference Manual — Intro 5: Stability conditions
# https://www.stata.com/manuals/dsgeintro5.pdf

test_that("DSGE manual 024 Intro 5: saddle-path stability failure and recovery", {
  res <- run_manual_example(
    c(
      'use "usmacro2.dta", clear',
      "capture dsge (p    = (1/{gamma})*F.p + {kappa}*y) ///",
      "             (y    = F.y - (r - F.p - z), unobserved) ///",
      "             (r    = {gamma}*p + u) ///",
      "             (F.u = {rho_u}*u, state) ///",
      "             (F.z = {rho_z1}*z + {rho_z2}*Lz, state) ///",
      "             (F.Lz = z, state noshock)",
      'display "FAIL_RC=" _rc',
      'display "SOLVE1_BEGIN"',
      "dsge (p    = (1/{gamma})*F.p + {kappa}*y) ///",
      "     (y    = F.y - (r - F.p - z), unobserved) ///",
      "     (r    = {gamma}*p + u) ///",
      "     (F.u = {rho_u}*u, state) ///",
      "     (F.z = {rho_z1}*z + {rho_z2}*Lz, state) ///",
      "     (F.Lz = z, state noshock), ///",
      "     solve noidencheck",
      'display "SOLVE1_LL=" e(ll)',
      'display "STAB1_BEGIN"',
      "estat stable",
      'display "STAB1=" r(stable)',
      'display "SOLVE2_BEGIN"',
      "dsge (p    = (1/{gamma})*F.p + {kappa}*y) ///",
      "     (y    = F.y - (r - F.p - z), unobserved) ///",
      "     (r    = {gamma}*p + u) ///",
      "     (F.u = {rho_u}*u, state) ///",
      "     (F.z = {rho_z1}*z + {rho_z2}*Lz, state) ///",
      "     (F.Lz = z, state noshock), ///",
      "     solve noidencheck from(gamma=1.2)",
      'display "SOLVE2_LL=" %16.10g e(ll)',
      'display "STAB2_BEGIN"',
      "estat stable",
      'display "STAB2=" r(stable)'
    ),
    data = "usmacro2"
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_equal(manual_num(res, "FAIL_RC"), 498)

  s1 <- manual_section(res, "SOLVE1_BEGIN", "STAB1_BEGIN")
  expect_manual_output_match(s1, "Log likelihood\\s*=\\s*\\.")
  expect_manual_row_approx(s1, "^\\s*gamma\\s+", 0.21, tol = 1e-6)
  expect_manual_row_approx(s1, "^\\s*kappa\\s+", 0.22, tol = 1e-6)
  expect_manual_row_approx(s1, "^\\s*rho_u\\s+", 0.23, tol = 1e-6)
  expect_manual_row_approx(s1, "^\\s*rho_z1\\s+", 0.24, tol = 1e-6)
  expect_manual_row_approx(s1, "^\\s*rho_z2\\s+", 0.25, tol = 1e-6)
  expect_manual_output_match(s1, "Warning: Model cannot be solved")
  expect_manual_output_match(s1, "not saddle-path stable")

  st1 <- manual_section(res, "STAB1_BEGIN", "SOLVE2_BEGIN")
  expect_manual_output_match(st1, "stable\\s+-\\.3942")
  expect_manual_output_match(st1, "stable\\s+\\.6342")
  expect_manual_output_match(st1, "stable\\s+\\.21")
  expect_manual_output_match(st1, "stable\\s+\\.23")
  expect_manual_output_match(st1, "unstable\\s+1\\.046")
  expect_manual_output_match(st1, "The process is not saddle-path stable\\.")
  expect_equal(manual_num(res, "STAB1"), 0)

  s2 <- manual_section(res, "SOLVE2_BEGIN", "STAB2_BEGIN")
  expect_manual_num_approx(res, "SOLVE2_LL", -1504.7564, tol = 1e-2)
  expect_manual_output_match(s2, "Note:\\s+Model solved at specified parameters\\.")

  st2 <- manual_section(res, "STAB2_BEGIN")
  expect_manual_output_match(st2, "stable\\s+-\\.3942")
  expect_manual_output_match(st2, "stable\\s+\\.6342")
  expect_manual_output_match(st2, "stable\\s+\\.23")
  expect_manual_output_match(st2, "unstable\\s+1\\.2")
  expect_manual_output_match(st2, "unstable\\s+1\\.264")
  expect_manual_output_match(st2, "The process is saddle-path stable\\.")
  expect_equal(manual_num(res, "STAB2"), 1)
})
