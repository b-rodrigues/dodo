# Stata 19 Base Reference Manual — qregpostestimation
# https://www.stata.com/manuals/rqregpostestimation.pdf
#
#   use "auto.dta"
#   qreg price weight length foreign, quantile(.25)
#   predict q25
#   qreg price weight length foreign, quantile(.75)
#   predict q75
#   generate iqr1 = q75 - q25
#   iqreg price weight length foreign, quantile(.25 .75)
#   predict iqr2
#   predict stdp, stdp
#   scatter iqr2 length
#   twoway contour iqr2 weight length, level(10)

test_that("qregpostestimation: manual example output", {
  res <- run_manual_example(
    c(
      'use "auto.dta", clear',
      "qreg price weight length foreign, quantile(.25)",
      "predict q25",
      "qreg price weight length foreign, quantile(.75)",
      "predict q75",
      "generate iqr1 = q75 - q25",
      "iqreg price weight length foreign, quantile(.25 .75)",
      "predict iqr2",
      "predict stdp, stdp",
      "summarize q25 q75 iqr1 iqr2 stdp",
      "scatter iqr2 length saving(iqr_scatter.gph, replace)",
      "twoway contour iqr2 weight length, level(10) saving(iqr_contour.gph, replace)",
      "graph export iqr.svg, replace"
    )
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "option xb assumed; fitted values")
  expect_manual_output_match(res, "q25\\s+74")
  expect_manual_output_match(res, "q75\\s+74")
  expect_manual_output_match(res, "iqr2\\s+74")
  expect_manual_output_match(res, "stdp\\s+74")
  expect_manual_plot_saved(res, "iqr.svg")
})

