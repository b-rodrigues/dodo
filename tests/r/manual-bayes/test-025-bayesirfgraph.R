# Stata 19 Bayesian Analysis Reference Manual — bayesirf graph
# https://www.stata.com/manuals/bayesbayesirfgraph.pdf
#
# Quick start:
#   bayesirf graph irf, impulse(y1) response(y2)
#   bayesirf graph oirf, impulse(y1) response(y2) lstep(3)
#   bayesirf graph oirf, impulse(y1) response(y2) lstep(3) individual

test_that("Bayesian manual 025 bayesirfgraph: IRF and orthogonalized IRF graphs are produced", {
  res <- run_manual_example(
    c(
      'use "lutkepohl2.dta", clear',
      "tsset qtr",
      "bayes, rseed(17) saving(bvar_mcmc) nomodelsummary: ///",
      "  var dln_inv dln_inc dln_consump if qtr>=tq(1961q2) & qtr<=tq(1978q4)",
      "bayesirf create birf1, step(8) set(birfex, replace)",
      "bayesirf graph irf, impulse(dln_inv) response(dln_inc)",
      "graph export bayesirf_graph.svg, replace",
      "bayesirf graph oirf, impulse(dln_inv) response(dln_inc) lstep(3)",
      "graph export bayesirf_graph_oirf.svg, replace",
      "bayesirf graph oirf, impulse(dln_inv) response(dln_inc) lstep(3) individual",
      "graph export bayesirf_graph_ind.svg, replace"
    ),
    data = "lutkepohl2"
  )

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_plot_saved(res, "bayesirf_graph.svg")
  expect_manual_plot_saved(res, "bayesirf_graph_oirf.svg")
  expect_manual_plot_saved(res, "bayesirf_graph_ind.svg")
  expect_manual_plots_distinct(res, c("bayesirf_graph.svg", "bayesirf_graph_oirf.svg", "bayesirf_graph_ind.svg"))
  expect_manual_svg_contains(res, "bayesirf_graph.svg", c("birf1", "dln_inv", "dln_inc"))
  expect_manual_svg_contains(res, "bayesirf_graph_oirf.svg", c("birf1", "dln_inv", "dln_inc"))
  expect_manual_svg_contains(res, "bayesirf_graph_ind.svg", c("birf1", "dln_inv", "dln_inc"))
})
