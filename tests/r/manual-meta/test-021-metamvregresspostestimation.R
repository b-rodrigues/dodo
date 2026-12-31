# Stata 19 Meta-Analysis Reference Manual — meta mvregress postestimation
# https://www.stata.com/manuals/metametamvregresspostestimation.pdf
#
# Examples 1-2: predict reffects + reses(, diagnostic) with stub wildcards,
# qnorm + graph combine, predict fitted depvar(#1/#2), twoway scatter + function.

test_that("meta mvregress postestimation examples 1-2", {
  res <- run_manual_example(
    c(
      'use "telomerase.dta", clear',
      "meta mvregress y*, wsevariables(s*) wcorrelation(0) random(reml, covariance(independent))",
      "predict double u*, reffects reses(se_u*, diagnostic)",
      'display "BLUPS"',
      "list trialnum u* se_u*",
      "generate double ustan1 = u1/se_u1",
      "generate double ustan2 = u2/se_u2",
      'label variable ustan1 "Std. predicted random effects u1"',
      'label variable ustan2 "Std. predicted random effects u2"',
      'qnorm ustan1, mlabel(trialnum) name(gr_u1) xtitle("Inverse normal")',
      'qnorm ustan2, mlabel(trialnum) name(gr_u2) xtitle("Inverse normal")',
      "graph combine gr_u1 gr_u2",
      'graph export "mv_qnorm.svg", replace',
      "predict double fit1, fitted depvar(#1)",
      "predict double fit2, fitted depvar(#2)",
      "twoway (scatter fit1 y1, mlabel(trialnum)) (function y = x, range(y1)), name(graph1) legend(off) xtitle(Observed values y1) ytitle(Fitted values)",
      "twoway (scatter fit2 y2, mlabel(trialnum)) (function y = x, range(y2)), name(graph2) legend(off) xtitle(Observed values y2) ytitle(Fitted values)",
      "graph combine graph1 graph2",
      'graph export "mv_fit.svg", replace'
    ),
    data = "telomerase"
  )

  expect_identical(res$status, 0L, info = res$output)

  bl <- manual_section(res, "BLUPS")
  expect_manual_row_approx(bl, "^\\s*1\\.\\s+1\\s+", c(-0.00803546, 0.87413065, 0.29790195, 1.2328506), tol = 1e-3)
  expect_manual_row_approx(bl, "^\\s*5\\.\\s+5\\s+", c(-0.20599987, 2.0787496, 0.33418853, 1.2382177), tol = 1e-3)
  expect_manual_row_approx(bl, "^\\s*7\\.\\s+7\\s+", c(-0.64318066, 0.67059071, 0.32901024, 1.0915151), tol = 1e-3)
  expect_manual_row_approx(bl, "^\\s*10\\.\\s+10\\s+", c(0.26661585, -2.8815512, 0.29607045, 1.4000379), tol = 1e-3)

  expect_manual_plot_saved(res, "mv_qnorm.svg")
  expect_manual_plot_saved(res, "mv_fit.svg")
})
