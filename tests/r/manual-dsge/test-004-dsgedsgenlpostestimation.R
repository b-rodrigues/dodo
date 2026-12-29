# Stata 19 DSGE Reference Manual — dsgenl postestimation
# https://www.stata.com/manuals/dsgedsgenlpostestimation.pdf
#
# Exercises predict, forecast, irf, estat covariance/policy/stable/steady/transition,
# and estimates store/restore/table after dsgenl.

test_that("DSGE manual 004 dsgenl postestimation: estat, predict, irf, forecast, estimates", {
  res <- run_manual_example(
    c(
      'use "usmacro2.dta", clear',
      "constraint 1 _b[alpha] = 0.33",
      "constraint 2 _b[beta]  = 0.99",
      "constraint 3 _b[delta] = 0.025",
      "constraint 4 _b[chi]   = 2",
      "dsgenl (1/c = {beta}*(1/F.c)*(1+F.r-{delta})) ///",
      "       ({chi}*h = w/c) ///",
      "       (y   = c + i) ///",
      "       (y   = z*k^{alpha}*h^(1-{alpha})) ///",
      "       (r   = {alpha}*y/k) ///",
      "       (w   = (1-{alpha})*y/h) ///",
      "       (F.k = i + (1-{delta})*k) ///",
      "       (ln(F.z) = {rho}*ln(z)) ///",
      "       , observed(y) unobserved(c i r w h) exostate(z) endostate(k) constraint(1/4) nolog",
      "estimates store rbc_nl",
      "estat steady",
      "estat stable",
      'display "STABLE=" r(stable)',
      "estat policy",
      "estat transition",
      "estat covariance y, addcovariance(L.y)",
      "predict yhat, xb rmse(yhat_se)",
      "predict sk sz, states smethod(filter)",
      "quietly summarize yhat",
      'display "YHAT_N=" r(N)',
      "quietly summarize sz",
      'display "SZ_N=" r(N)',
      "irf set nlpe.irf, replace",
      "irf create nl1, step(10)",
      "irf table irf, impulse(z) response(y c i)",
      "tsappend, add(4)",
      "forecast create nlfc, replace",
      "forecast estimates rbc_nl",
      "forecast solve, prefix(nl_) begin(tq(2016q1))",
      "quietly summarize nl_y if dateq >= tq(2016q1)",
      'display "NL_FC_N=" r(N)'
    ),
    data = "usmacro2"
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_equal(manual_num(res, "STABLE"), 1)
  expect_manual_output_match(res, "The process is saddle-path stable\\.")
  expect_manual_output_match(res, "Location of model steady-state")
  expect_manual_output_match(res, "Policy matrix")
  expect_manual_output_match(res, "Transition matrix of state variables")
  expect_manual_output_match(res, "Estimated covariances of model variables")
  expect_equal(manual_num(res, "YHAT_N"), 244)
  expect_equal(manual_num(res, "SZ_N"), 244)
  expect_equal(manual_num(res, "NL_FC_N"), 4)
})
