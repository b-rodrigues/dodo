# Stata 19 Bayesian Analysis Reference Manual — bayesirf ctable
# https://www.stata.com/manuals/bayesbayesirfctable.pdf
#
# Quick start:
#   bayesirf ctable (birf y1 y2 oirf) (birf y1 y2 cirf)
#   bayesirf ctable (birf y1 y2 oirf) (birf y1 y2 cirf), step(4) clevel(80)

test_that("Bayesian manual 024 bayesirfctable: combined IRF table reports oirf and cirf", {
  res <- run_manual_example(
    c(
      'use "lutkepohl2.dta", clear',
      "tsset qtr",
      "bayes, rseed(17) saving(bvar_mcmc) nomodelsummary: ///",
      "  var dln_inv dln_inc dln_consump if qtr>=tq(1961q2) & qtr<=tq(1978q4)",
      "bayesirf create birf1, step(8) set(birfex, replace) mcmcsaving(birf1mcmc)",
      "set linesize 120",
      "bayesirf ctable (birf1 dln_inv dln_inc oirf) (birf1 dln_inv dln_inc cirf)",
      "bayesirf ctable (birf1 dln_inv dln_inc oirf) (birf1 dln_inv dln_inc cirf), ///",
      "  step(4) clevel(80)"
    ),
    data = "lutkepohl2"
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "irfname = birf1")
  expect_manual_output_match(res, "impulse = dln_inv")
  expect_manual_output_match(res, "response = dln_inc")
  expect_manual_output_match(res, "\\boirf\\b")
  expect_manual_output_match(res, "\\bcirf\\b")
  expect_manual_output_match(res, "Step")
  expect_manual_output_match(res, "Posterior means reported")
  expect_manual_output_match(res, "95% equal-tailed credible lower and upper bounds reported")
  expect_manual_output_match(res, "80% equal-tailed credible lower and upper bounds reported")
  expect_equal(length(manual_all_row_numbers(res, "^\\s*4\\b\\s*(?:[|│]\\s*)?", min_cols = 6L)), 2L)
  expect_equal(length(manual_all_row_numbers(res, "^\\s*8\\b\\s*(?:[|│]\\s*)?", min_cols = 6L)), 1L)
})
