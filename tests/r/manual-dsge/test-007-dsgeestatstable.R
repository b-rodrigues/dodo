# Stata 19 DSGE Reference Manual — estat stable
# https://www.stata.com/manuals/dsgeestatstable.pdf
#
# Exercises estat stable for both unstable and saddle-path stable parameter vectors.

test_that("DSGE manual 007 estat stable: unstable and stable systems with stored results", {
  res <- run_manual_example(
    c(
      'use "usmacro2.dta", clear',
      "dsge (p    = (1/{gamma})*F.p + {kappa}*y) ///",
      "     (y    = F.y - (r - F.p - z), unobserved) ///",
      "     (r    = {gamma}*p + u) ///",
      "     (F.u = {rho_u}*u, state) ///",
      "     (F.z = {rho_z1}*z + {rho_z2}*Lz, state) ///",
      "     (F.Lz = z, state noshock), ///",
      "     solve noidencheck",
      'display "UNSTABLE_BEGIN"',
      "estat stable",
      'display "UNSTABLE_FLAG=" r(stable)',
      'display "UNSTABLE_DIM=" rowsof(r(eigenvalues)) "x" colsof(r(eigenvalues))',
      "dsge (p    = (1/{gamma})*F.p + {kappa}*y) ///",
      "     (y    = F.y - (r - F.p - z), unobserved) ///",
      "     (r    = {gamma}*p + u) ///",
      "     (F.u = {rho_u}*u, state) ///",
      "     (F.z = {rho_z1}*z + {rho_z2}*Lz, state) ///",
      "     (F.Lz = z, state noshock), ///",
      "     solve noidencheck from(gamma=1.2)",
      'display "STABLE_BEGIN"',
      "estat stable",
      'display "STABLE_FLAG=" r(stable)',
      'display "STABLE_DIM=" rowsof(r(eigenvalues)) "x" colsof(r(eigenvalues))'
    ),
    data = "usmacro2"
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)

  uns <- manual_section(res, "UNSTABLE_BEGIN", "UNSTABLE_FLAG=")
  expect_manual_output_match(uns, "Stability results")
  expect_manual_output_match(uns, "The process is not saddle-path stable\\.")
  expect_manual_output_match(uns, "3 stable eigenvalues and 3")
  expect_equal(manual_num(res, "UNSTABLE_FLAG"), 0)
  expect_equal(manual_tag(res, "UNSTABLE_DIM"), "1x6")

  stb <- manual_section(res, "STABLE_BEGIN", "STABLE_FLAG=")
  expect_manual_output_match(stb, "Stability results")
  expect_manual_output_match(stb, "The process is saddle-path stable\\.")
  expect_equal(manual_num(res, "STABLE_FLAG"), 1)
  expect_equal(manual_tag(res, "STABLE_DIM"), "1x6")
})
