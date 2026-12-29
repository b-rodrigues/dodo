# Stata 19 Bayesian Model Averaging Reference Manual — bmagraph varmap
# https://www.stata.com/manuals/bmabmagraphvarmap.pdf
#
# Example 1: Variable-inclusion map after BMA regression
#   use performance, clear
#   bmaregress rating complaints-advance
#   bmagraph varmap
# Example 2: Customizing the variable-inclusion map
#   bmagraph varmap, top(5)
#   bmagraph varmap, equalwidths pipcutoff(.16)

test_that("BMA manual 006 bmagraph varmap: variable-inclusion map options work", {
  res <- run_manual_example(
    c(
      'use "performance.dta", clear',
      "bmaregress rating complaints-advance",
      "bmagraph varmap",
      'graph export varmap_all.svg, replace',
      "bmagraph varmap, top(5)",
      'graph export varmap_top5.svg, replace',
      "bmagraph varmap, equalwidths pipcutoff(.16)",
      'graph export varmap_equalwidths.svg, replace'
    ),
    data = "performance"
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "Computing model probabilities \\.\\.\\.")
  expect_manual_plot_saved(res, "varmap_all.svg")
  expect_manual_plot_saved(res, "varmap_top5.svg")
  expect_manual_plot_saved(res, "varmap_equalwidths.svg")
  expect_manual_plots_distinct(res, c(
    "varmap_all.svg",
    "varmap_top5.svg",
    "varmap_equalwidths.svg"
  ))
})
