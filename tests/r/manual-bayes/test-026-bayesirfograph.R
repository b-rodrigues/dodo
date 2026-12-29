# Stata 19 Bayesian Analysis Reference Manual — bayesirf ograph
# https://www.stata.com/manuals/bayesbayesirfograph.pdf
#
# Quick start:
#   bayesirf ograph (birf y1 y2 oirf) (birf y1 y2 cirf)

test_that("Bayesian manual 026 bayesirfograph: overlaid IRF graph is produced", {
  res <- run_manual_example(
    c(
      'use "lutkepohl2.dta", clear',
      "tsset qtr",
      "bayes, rseed(17) saving(bvar_mcmc) nomodelsummary: ///",
      "  var dln_inv dln_inc dln_consump if qtr>=tq(1961q2) & qtr<=tq(1978q4)",
      "bayesirf create birf1, step(8) set(birfex, replace)",
      "bayesirf ograph (birf1 dln_inv dln_inc oirf) (birf1 dln_inv dln_inc cirf)",
      "graph export bayesirf_ograph.svg, replace",
      "bayesirf ograph (birf1 dln_inv dln_inc oirf) (birf1 dln_inv dln_inc cirf), cri",
      "graph export bayesirf_ograph_cri.svg, replace"
    ),
    data = "lutkepohl2"
  )

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_plot_saved(res, "bayesirf_ograph.svg")
  expect_manual_plot_saved(res, "bayesirf_ograph_cri.svg")
  expect_manual_plots_distinct(res, c("bayesirf_ograph.svg", "bayesirf_ograph_cri.svg"))
  expect_manual_svg_contains(res, "bayesirf_ograph.svg", c("birf1", "dln_inv", "dln_inc"))
  expect_manual_svg_contains(res, "bayesirf_ograph_cri.svg", c("birf1", "dln_inv", "dln_inc"))
  expect_gt(
    manual_svg_shape_count(res, "bayesirf_ograph_cri.svg"),
    manual_svg_shape_count(res, "bayesirf_ograph.svg")
  )
})
