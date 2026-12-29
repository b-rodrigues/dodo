# Stata 19 DSGE Reference Manual — dsge postestimation
# https://www.stata.com/manuals/dsgedsgepostestimation.pdf
#
# Exercises predict (xb, states, smethod(onestep|filter), rmse(), dynamic()),
# estat ic|summarize|vce, nlcom, test, testnl, lrtest, irf, and forecast.

test_that("DSGE manual 002 dsge postestimation: predict options and standard postestimation", {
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
      "predict dep*, rmse(rdep*)",
      "predict st_os*, states smethod(onestep)",
      "predict st_flt*, states smethod(filter)",
      "predict p_dyn r_dyn, dynamic(tq(2010q1))",
      "summarize dep1 dep2 rdep1 rdep2 st_os1 st_flt1 p_dyn r_dyn",
      'display "DEP1_MEAN=" %16.10g r(mean)',
      "quietly summarize dep1",
      'display "DEP1_N=" r(N)',
      "quietly summarize rdep1",
      'display "RDEP1_MIN=" %16.10g r(min)',
      "quietly summarize st_flt1",
      'display "ST_FLT1_N=" r(N)',
      "quietly summarize p_dyn if dateq >= tq(2010q1)",
      'display "DYN_N=" r(N)',
      "estat ic",
      "estat summarize",
      "estat vce",
      'display "VCE_DIM=" rowsof(r(V)) "x" colsof(r(V))',
      "nlcom 1/_b[psi]",
      "test _b[rhou] = 0.7",
      "testnl 1/_b[psi] = 0.5"
    ),
    data = "usmacro2"
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "\\(option xb assumed; fitted values\\)")
  expect_equal(manual_num(res, "DEP1_N"), 244)
  expect_true(is.finite(manual_num(res, "RDEP1_MIN")) && manual_num(res, "RDEP1_MIN") > 0)
  expect_equal(manual_num(res, "ST_FLT1_N"), 244)
  expect_true(manual_num(res, "DYN_N") > 0)
  expect_manual_output_match(res, "Akaike.s information criterion")
  expect_manual_output_match(res, "Estimation sample dsge")
  expect_equal(manual_tag(res, "VCE_DIM"), "7x7")
  expect_manual_output_match(res, "_nl_1")
  expect_manual_output_match(res, "chi2\\(\\s*1\\)\\s*=")
})

test_that("DSGE manual 002 dsge postestimation: irf and forecast workflows", {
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
      "irf set test_dsge.irf, replace",
      "irf create m1, step(8)",
      "irf dir",
      "irf describe m1",
      "irf table irf, impulse(u) response(p r u)",
      "irf graph irf, impulse(u) response(x p r u) byopts(yrescale)",
      'graph export "dsge_irf.svg", replace',
      "estimates store m1_est",
      "tsappend, add(4)",
      "forecast create fc_dsge, replace",
      "forecast estimates m1_est",
      "forecast solve, prefix(f_) begin(tq(2016q1))",
      "quietly summarize f_p if dateq >= tq(2016q1)",
      'display "FC_N=" r(N)'
    ),
    data = "usmacro2"
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "file test_dsge\\.irf created")
  expect_manual_output_match(res, "file test_dsge\\.irf now active")
  expect_manual_output_match(res, "file test_dsge\\.irf updated")
  expect_manual_plot_saved(res, "dsge_irf.svg")
  expect_manual_output_match(res, "Added estimation results from dsge\\.")
  expect_manual_output_match(res, "Forecast model fc_dsge now contains 2 endogenous variables\\.")
  expect_equal(manual_num(res, "FC_N"), 4)
})
