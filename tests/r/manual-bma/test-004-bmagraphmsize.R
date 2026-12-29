# Stata 19 Bayesian Model Averaging Reference Manual — bmagraph msize
# https://www.stata.com/manuals/bmabmagraphmsize.pdf
#
# Example 1: Model-size distributions for BMA models using enumeration
#   use performance, clear
#   bmaregress rating complaints-advance
#   bmagraph msize
# Example 2: MC3 sampling version
#   bmaregress rating complaints-advance, sampling rseed(18)
#   bmagraph msize

test_that("BMA manual 004 bmagraph msize: model-size distribution plots are produced", {
  res <- run_manual_example(
    c(
      'use "performance.dta", clear',
      "bmaregress rating complaints-advance",
      "bmagraph msize",
      'graph export msize_enum.svg, replace',
      "bmaregress rating complaints-advance, sampling rseed(18)",
      "bmagraph msize",
      'graph export msize_sampling.svg, replace'
    ),
    data = "performance"
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "Model enumeration")
  expect_manual_output_match(res, "frequency posterior model-size distribution not available")
  expect_manual_output_match(res, "MC3 sampling")
  expect_manual_output_match(res, "Acceptance rate\\s+=\\s+0\\.2417")
  expect_manual_plot_saved(res, "msize_enum.svg")
  expect_manual_plot_saved(res, "msize_sampling.svg")
  expect_manual_plots_distinct(res, c("msize_enum.svg", "msize_sampling.svg"))
})
