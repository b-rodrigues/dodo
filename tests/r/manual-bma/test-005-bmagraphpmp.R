# Stata 19 Bayesian Model Averaging Reference Manual — bmagraph pmp
# https://www.stata.com/manuals/bmabmagraphpmp.pdf
#
# Example 1: Analytical and frequency PMPs
#   use performance, clear
#   bmaregress rating complaints-advance, sampling rseed(18) notable
#   bmagraph pmp
#   bmagraph pmp, cumulative

test_that("BMA manual 005 bmagraph pmp: PMP and CPMP plots are produced", {
  res <- run_manual_example(
    c(
      'use "performance.dta", clear',
      "bmaregress rating complaints-advance, sampling rseed(18) notable",
      "bmagraph pmp",
      'graph export pmp.svg, replace',
      "bmagraph pmp, cumulative",
      'graph export pmp_cumulative.svg, replace'
    ),
    data = "performance"
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "Bayesian model averaging\\s+No\\. of obs\\s+=\\s+30")
  expect_manual_output_match(res, "MC3 sampling")
  expect_manual_output_match(res, "No\\. of models\\s+=\\s+32")
  expect_manual_output_match(res, "For CPMP >= \\.9 =\\s+10")
  expect_manual_output_match(res, "Acceptance rate\\s+=\\s+0\\.2417")
  expect_manual_output_match(res, "Sampling correlation = 0\\.9990")
  expect_manual_plot_saved(res, "pmp.svg")
  expect_manual_plot_saved(res, "pmp_cumulative.svg")
  expect_manual_plots_distinct(res, c("pmp.svg", "pmp_cumulative.svg"))
})
