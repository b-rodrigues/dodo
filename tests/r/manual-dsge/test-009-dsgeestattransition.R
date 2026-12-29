# Stata 19 DSGE Reference Manual — estat transition
# https://www.stata.com/manuals/dsgeestattransition.pdf
#
# Exercises estat transition default, compact, level(90), post, and stored results.

test_that("DSGE manual 009 estat transition: default, compact, level(90), and post", {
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
      "estat transition",
      'display "RTRANS=" rowsof(r(transition)) "x" colsof(r(transition))',
      'display "RB=" rowsof(r(b)) "x" colsof(r(b))',
      'display "RV=" rowsof(r(V)) "x" colsof(r(V))',
      'display "COMPACT_BEGIN"',
      "estat transition, compact",
      'display "LVL90_BEGIN"',
      "estat transition, level(90)",
      'display "POST_BEGIN"',
      "estat transition, post",
      'display "ETRANS=" rowsof(e(transition)) "x" colsof(e(transition))',
      'display "EB=" rowsof(e(b)) "x" colsof(e(b))',
      'display "EV=" rowsof(e(V)) "x" colsof(e(V))',
      'display "EPROP=" e(properties)'
    ),
    data = "usmacro2"
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  def <- manual_section(res, "DEF_BEGIN", "RTRANS=")
  expect_manual_output_match(def, "Transition matrix of state variables")
  expect_manual_output_match(def, "Delta-method")
  expect_manual_row_approx(def, "^\\s*u\\s+", c(0.7005483, 0.0452604), tol = 1e-3)
  expect_manual_row_approx(def, "^\\s*g\\s+", c(0.9545257, 0.0186424), tol = 1e-3)

  expect_equal(manual_tag(res, "RTRANS"), "2x2")
  expect_equal(manual_tag(res, "RB"), "1x4")
  expect_equal(manual_tag(res, "RV"), "4x4")

  cmp <- manual_section(res, "COMPACT_BEGIN", "LVL90_BEGIN")
  expect_manual_output_match(cmp, "Transition matrix of state variables")

  l90 <- manual_section(res, "LVL90_BEGIN", "POST_BEGIN")
  expect_manual_output_match(l90, "\\[90% conf\\. interval\\]")

  expect_equal(manual_tag(res, "ETRANS"), "2x2")
  expect_equal(manual_tag(res, "EB"), "1x4")
  expect_equal(manual_tag(res, "EV"), "4x4")
  expect_equal(manual_tag(res, "EPROP"), "b V")
})
