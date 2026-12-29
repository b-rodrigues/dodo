# Stata 19 DSGE Reference Manual — Intro 3a: New Keynesian model
# https://www.stata.com/manuals/dsgeintro3a.pdf

test_that("DSGE manual 011 Intro 3a: linear New Keynesian model and predictions", {
  res <- run_manual_example(
    c(
      'use "usmacro2.dta", clear',
      "constraint 1 _b[beta]=0.96",
      "dsge (p = {beta}*F.p + {kappa}*x) ///",
      "     (x = F.x - (r - F.p - g), unobserved) ///",
      "     (r = {psi}*p + u) ///",
      "     (F.u = {rhou}*u, state) ///",
      "     (F.g = {rhog}*g, state), ///",
      "     from(psi=1.5) constraint(1)",
      'display "LL=" %16.10g e(ll)',
      'display "N=" e(N)',
      'display "POL_BEGIN"',
      "estat policy",
      'display "TRANS_BEGIN"',
      "estat transition",
      'display "PRED_BEGIN"',
      "predict dep*",
      "tsline p dep1, legend(col(1))",
      'graph export "intro3a_dep.svg", replace',
      "predict state1, state",
      "tsline state1",
      'graph export "intro3a_state.svg", replace',
      "quietly summarize dep1",
      'display "DEP1_N=" r(N)',
      "quietly summarize state1",
      'display "STATE1_N=" r(N)'
    ),
    data = "usmacro2"
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "Sample:\\s+1955q1\\s+thru\\s+2015q4")
  expect_equal(manual_num(res, "N"), 244)
  expect_manual_num_approx(res, "LL", -753.57131, tol = 1e-3)
  expect_manual_row_approx(res, "^\\s*kappa\\s+", c(0.0849631, 0.0287693), tol = 1e-3)
  expect_manual_row_approx(res, "^\\s*psi\\s+", c(1.943004, 0.2957869), tol = 1e-2)
  expect_manual_row_approx(res, "^\\s*rhou\\s+", c(0.7005483, 0.0452604), tol = 1e-3)
  expect_manual_row_approx(res, "^\\s*rhog\\s+", c(0.9545257, 0.0186424), tol = 1e-3)
  expect_manual_row_approx(res, "^\\s*sd\\(e\\.u\\)\\s+", c(2.318204, 0.3047434), tol = 1e-2)
  expect_manual_row_approx(res, "^\\s*sd\\(e\\.g\\)\\s+", c(0.5689891, 0.0982975), tol = 1e-2)

  pol <- manual_section(res, "POL_BEGIN", "TRANS_BEGIN")
  expect_manual_row_approx(pol, "^\\s*u\\s+", c(-0.4172521, 0.0393609), tol = 1e-3)
  expect_manual_row_approx(pol, "^\\s*g\\s+", c(0.9678177, 0.2777452), tol = 5e-3)
  expect_manual_row_approx(pol, "^\\s*u\\s+", c(-1.608216, 0.405054), tol = 5e-3)
  expect_manual_row_approx(pol, "^\\s*g\\s+", c(0.9529203, 0.4813931), tol = 1e-2)
  expect_manual_row_approx(pol, "^\\s*u\\s+", c(0.1892776, 0.059166), tol = 1e-3)
  expect_manual_row_approx(pol, "^\\s*g\\s+", c(1.880474, 0.2616), tol = 5e-3)

  tr <- manual_section(res, "TRANS_BEGIN", "PRED_BEGIN")
  expect_manual_row_approx(tr, "^\\s*u\\s+", c(0.7005483, 0.0452604), tol = 1e-3)
  expect_manual_row_approx(tr, "^\\s*g\\s+", c(0.9545257, 0.0186424), tol = 1e-3)

  expect_manual_output_match(res, "\\(option xb assumed; fitted values\\)")
  expect_equal(manual_num(res, "DEP1_N"), 244)
  expect_equal(manual_num(res, "STATE1_N"), 244)
  expect_manual_plot_saved(res, "intro3a_dep.svg")
  expect_manual_plot_saved(res, "intro3a_state.svg")
  expect_manual_plots_distinct(res, c("intro3a_dep.svg", "intro3a_state.svg"))
})
