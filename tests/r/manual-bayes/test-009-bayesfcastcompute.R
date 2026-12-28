# Stata 19 Bayesian Analysis Reference Manual — bayesfcast compute
# https://www.stata.com/manuals/bayesbayesfcastcompute.pdf
#
# Example 1:
#   use lutkepohl2, clear
#   tsset qtr
#   bayes, rseed(17) ...: var dln_inv dln_inc dln_consump if qtr<tq(1979q1)
#   bayesfcast compute b1_, step(8)
# The forecast variables are prefixed b1_ and populated for the forecast horizon.

test_that("Bayesian manual 009 bayesfcastcompute: dynamic VAR forecasts are computed", {
  res <- run_manual_example(
    c(
      'use "lutkepohl2.dta", clear',
      "tsset qtr",
      "bayes, rseed(17) nomodelsummary notable noheader: ///",
      "  var dln_inv dln_inc dln_consump if qtr<tq(1979q1)",
      "bayes, saving(bfcastex1, replace)",
      "bayesfcast compute b1_, step(8)",
      "count if !missing(b1_dln_inv)",
      'display "FC_N=" r(N)',
      "count if !missing(b1_dln_inv) & qtr>=tq(1978q4) & qtr<=tq(1980q4)",
      'display "FC_RANGE_N=" r(N)',
      "count if b1_dln_inv_sd > 0 & b1_dln_inv_lb < b1_dln_inv & b1_dln_inv < b1_dln_inv_ub & qtr>=tq(1979q1) & qtr<=tq(1980q4)",
      'display "FC_VALID_OOS=" r(N)',
      "quietly summarize b1_dln_inv if qtr==tq(1978q4)",
      "local fc_anchor = r(mean)",
      "quietly summarize dln_inv if qtr==tq(1978q4)",
      'display "FC_ANCHOR_DIFF=" abs(`fc_anchor\' - r(mean))',
      "describe b1_*",
      'display "FC_DTA=" fileexists("bfcastex1.dta")'
    ),
    data = "lutkepohl2"
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "b1_dln_inv")
  expect_manual_output_match(res, "b1_dln_inc")
  expect_manual_output_match(res, "b1_dln_consump")
  expect_manual_output_match(res, "b1_dln_inv_sd")
  expect_manual_output_match(res, "b1_dln_inv_lb")
  expect_manual_output_match(res, "b1_dln_inv_ub")
  expect_equal(manual_num(res, "FC_N"), 9)
  expect_equal(manual_num(res, "FC_RANGE_N"), 9)
  expect_equal(manual_num(res, "FC_VALID_OOS"), 8)
  expect_manual_num_approx(res, "FC_ANCHOR_DIFF", 0, tol = 1e-10)
  expect_equal(manual_num(res, "FC_DTA"), 1)
})
