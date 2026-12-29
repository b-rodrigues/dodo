# Stata 19 Bayesian Analysis Reference Manual — bayesirf cgraph
# https://www.stata.com/manuals/bayesbayesirfcgraph.pdf
#
# Quick start:
#   bayesirf cgraph (birf y1 y2 oirf) (birf y1 y2 cirf)
# The test creates an IRF file from a bayes: var fit and combines oirf and cirf
# graphs using the same variable names.

test_that("Bayesian manual 022 bayesirfcgraph: combined IRF graph is produced", {
  res <- run_manual_example(
    c(
      'use "lutkepohl2.dta", clear',
      "tsset qtr",
      "bayes, rseed(17) saving(bvar_mcmc) nomodelsummary: ///",
      "  var dln_inv dln_inc dln_consump if qtr>=tq(1961q2) & qtr<=tq(1978q4)",
      "bayesirf create birf1, step(8) set(birfex, replace) mcmcsaving(birf1mcmc)",
      "bayesirf cgraph (birf1 dln_inv dln_inc oirf) (birf1 dln_inv dln_inc cirf)",
      "graph export bayesirf_cgraph.svg, replace",
      "bayesirf cgraph (birf1 dln_inv dln_inc oirf) (birf1 dln_inv dln_inc cirf), ///",
      "  ustep(4) clevel(80)",
      "graph export bayesirf_cgraph_80.svg, replace"
    ),
    data = "lutkepohl2"
  )

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_plot_saved(res, "bayesirf_cgraph.svg")
  expect_manual_plot_saved(res, "bayesirf_cgraph_80.svg")
  expect_manual_plots_distinct(res, c("bayesirf_cgraph.svg", "bayesirf_cgraph_80.svg"))
  expect_manual_svg_contains(res, "bayesirf_cgraph.svg", c("birf1", "dln_inv", "dln_inc"))
  expect_manual_svg_contains(res, "bayesirf_cgraph_80.svg", c("birf1", "dln_inv", "dln_inc"))
})
