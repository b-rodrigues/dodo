# Stata 19 Bayesian Analysis Reference Manual — bayesgraph
# https://www.stata.com/manuals/bayesbayesgraph.pdf
#
# Example: Graphical summaries and convergence diagnostics after bayesmh
#   use auto, clear
#   bayesmh mpg, likelihood(normal({var}))
#       prior({mpg:_cons}, normal(0,1000))
#       prior({var}, igamma(0.1,0.1)) block({var}, gibbs) rseed(14)
#   bayesgraph diagnostics {mpg:_cons}
#   bayesgraph trace _all
#   bayesgraph ac _all, byparm

test_that("Bayesian manual 014 bayesgraph: diagnostics graph is produced and exported", {
  res <- run_manual_example(
    c(
      'use "auto.dta", clear',
      "bayesmh mpg, likelihood(normal({var})) ///",
      "  prior({mpg:_cons}, normal(0,1000)) ///",
      "  prior({var}, igamma(0.1,0.1)) block({var}, gibbs) rseed(14)",
      "bayesgraph diagnostics {mpg:_cons}",
      "graph export bayesgraph_diag.svg, replace",
      "bayesgraph trace _all",
      "graph export bayesgraph_trace.svg, replace",
      "bayesgraph ac _all, byparm",
      "graph export bayesgraph_ac.svg, replace"
    ),
    data = "auto"
  )

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_bayes_fit_header(res, n_obs = 74)
  expect_manual_output_match(res, "Bayesian normal regression")
  expect_manual_output_match(res, "Metropolis(?:--|–|-\\s*)Hastings and Gibbs sampling")
  expect_manual_output_match(res, "\\{mpg:_cons\\} ~ normal\\(0,1000\\)")
  expect_manual_output_match(res, "\\{var\\} ~ igamma\\(0\\.1,0\\.1\\)")
  expect_manual_bayes_mean(res, "^\\s*_cons\\s+", 21.29231, 0.6648867)
  expect_manual_bayes_mean(res, "^\\s*var\\s+", 34.2805, 5.844213)
  expect_manual_plot_saved(res, "bayesgraph_diag.svg")
  expect_manual_plot_saved(res, "bayesgraph_trace.svg")
  expect_manual_plot_saved(res, "bayesgraph_ac.svg")
  expect_manual_plots_distinct(res, c("bayesgraph_diag.svg", "bayesgraph_trace.svg", "bayesgraph_ac.svg"))
  expect_manual_svg_contains(res, "bayesgraph_diag.svg", c("_cons"))
  expect_manual_svg_contains(res, "bayesgraph_trace.svg", c("_cons", "\\bvar\\b"))
  expect_manual_svg_contains(res, "bayesgraph_ac.svg", c("_cons", "\\bvar\\b"))
})
