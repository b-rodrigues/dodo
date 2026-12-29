# Stata 19 DSGE Reference Manual — estat policy
# https://www.stata.com/manuals/dsgeestatpolicy.pdf
#
# Exercises estat policy default, compact, level(90), post, and stored results.

test_that("DSGE manual 006 estat policy: default, compact, level(90), and post", {
  res <- run_manual_example(
    c(
      'use "usmacro2.dta", clear',
      "constraint 1 _b[beta]=0.96",
      "dsge (p = {beta}*F.p + {kappa}*x) ///",
      "     (x = F.x - (r - F.p - g), unobserved) ///",
      "     (r = {psi}*p + u) ///",
      "     (F.u = {rhou}*u, state) ///",
      "     (F.g = {rhog}*g, state), ///",
      "     from(psi=1.5) constraint(1) nolog",
      'display "DEF_BEGIN"',
      "estat policy",
      'display "RPOL=" rowsof(r(policy)) "x" colsof(r(policy))',
      'display "RB=" rowsof(r(b)) "x" colsof(r(b))',
      'display "RV=" rowsof(r(V)) "x" colsof(r(V))',
      'display "COMPACT_BEGIN"',
      "estat policy, compact",
      'display "LVL90_BEGIN"',
      "estat policy, level(90)",
      'display "POST_BEGIN"',
      "estat policy, post",
      'display "EPOL=" rowsof(e(policy)) "x" colsof(e(policy))',
      'display "EB=" rowsof(e(b)) "x" colsof(e(b))',
      'display "EV=" rowsof(e(V)) "x" colsof(e(V))',
      'display "EPROP=" e(properties)'
    ),
    data = "usmacro2"
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  def <- manual_section(res, "DEF_BEGIN", "RPOL=")
  expect_manual_output_match(def, "Policy matrix")
  expect_manual_output_match(def, "Delta-method")
  expect_manual_row_approx(def, "^\\s*u\\s+", c(-0.4172521, 0.0393609), tol = 1e-3)
  expect_manual_row_approx(def, "^\\s*g\\s+", c(0.9678177, 0.2777452), tol = 5e-3)

  expect_equal(manual_tag(res, "RPOL"), "3x2")
  expect_equal(manual_tag(res, "RB"), "1x6")
  expect_equal(manual_tag(res, "RV"), "6x6")

  cmp <- manual_section(res, "COMPACT_BEGIN", "LVL90_BEGIN")
  expect_manual_output_match(cmp, "Policy matrix")
  expect_manual_row_approx(cmp, "^\\s*p\\s+", c(-0.4172521, 0.9678177), tol = 1e-3)
  expect_manual_row_approx(cmp, "^\\s*x\\s+", c(-1.608216, 0.9529203), tol = 5e-3)
  expect_manual_row_approx(cmp, "^\\s*r\\s+", c(0.1892776, 1.880474), tol = 5e-3)

  l90 <- manual_section(res, "LVL90_BEGIN", "POST_BEGIN")
  expect_manual_output_match(l90, "\\[90% conf\\. interval\\]")

  expect_equal(manual_tag(res, "EPOL"), "3x2")
  expect_equal(manual_tag(res, "EB"), "1x6")
  expect_equal(manual_tag(res, "EV"), "6x6")
  expect_equal(manual_tag(res, "EPROP"), "b V")
})
