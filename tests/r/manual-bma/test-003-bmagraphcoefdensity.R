# Stata 19 Bayesian Model Averaging Reference Manual — bmagraph coefdensity
# https://www.stata.com/manuals/bmabmagraphcoefdensity.pdf
#
# Example 1: Posterior density plots for BMA linear regression using enumeration
#   use performance, clear
#   bmaregress rating complaints-advance
#   bmagraph coefdensity {complaints}
#   bmagraph coefdensity {learning}, lcolor(cyan)
#   bmagraph coefdensity _all, combine(rows(2))

test_that("BMA manual 003 bmagraph coefdensity: analytical density plots are produced", {
  res <- run_manual_example(
    c(
      'use "performance.dta", clear',
      "bmaregress rating complaints-advance",
      "bmagraph coefdensity {complaints}",
      'graph export coefdensity_complaints.svg, replace',
      "bmagraph coefdensity {learning}, lcolor(cyan)",
      'graph export coefdensity_learning.svg, replace',
      "bmagraph coefdensity _all, combine(rows(2))",
      'graph export coefdensity_all.svg, replace'
    ),
    data = "performance"
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "Bayesian model averaging")
  expect_manual_output_match(res, "No\\. of models\\s+=\\s+64")
  expect_manual_plot_saved(res, "coefdensity_complaints.svg")
  expect_manual_plot_saved(res, "coefdensity_learning.svg")
  expect_manual_plot_saved(res, "coefdensity_all.svg")
  expect_manual_plots_distinct(res, c(
    "coefdensity_complaints.svg",
    "coefdensity_learning.svg",
    "coefdensity_all.svg"
  ))
})
