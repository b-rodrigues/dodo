# Stata 19 Bayesian Analysis Reference Manual — bayesfcast graph
# https://www.stata.com/manuals/bayesbayesfcastgraph.pdf
#
# Example 1 (continued):
#   bayesfcast compute b1_, step(8)
#   bayesfcast graph b1_dln_inc b1_dln_inv b1_dln_consump, observed
# Quick start also documents nocri to suppress credible bands.

test_that("Bayesian manual 010 bayesfcastgraph: forecast graphs include credible bands", {
  res <- run_manual_example(
    c(
      'use "lutkepohl2.dta", clear',
      "tsset qtr",
      "bayes, rseed(17) nomodelsummary notable noheader: ///",
      "  var dln_inv dln_inc dln_consump if qtr<tq(1979q1)",
      "bayes, saving(bfcastex1, replace)",
      "bayesfcast compute b1_, step(8)",
      "bayesfcast graph b1_dln_inc b1_dln_inv b1_dln_consump, observed",
      "graph export bayesfcast_graph.svg, replace",
      "bayesfcast graph b1_dln_inc b1_dln_inv b1_dln_consump, observed nocri",
      "graph export bayesfcast_graph_nocri.svg, replace"
    ),
    data = "lutkepohl2"
  )

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_plot_saved(res, "bayesfcast_graph.svg")
  expect_manual_plot_saved(res, "bayesfcast_graph_nocri.svg")
  expect_manual_plots_distinct(res, c("bayesfcast_graph.svg", "bayesfcast_graph_nocri.svg"))
  expect_manual_svg_contains(res, "bayesfcast_graph.svg", c("dln_inc", "dln_inv", "dln_consump"))
  expect_manual_svg_contains(res, "bayesfcast_graph_nocri.svg", c("dln_inc", "dln_inv", "dln_consump"))
  expect_gt(
    manual_svg_shape_count(res, "bayesfcast_graph.svg"),
    manual_svg_shape_count(res, "bayesfcast_graph_nocri.svg")
  )
})
