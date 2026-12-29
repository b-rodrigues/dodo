# Stata 19 Item Response Theory Reference Manual — irtgraph iif
# https://www.stata.com/manuals/irtirtgraphiif.pdf
#
# Example 1: IIF for binary items (masc1.dta, 2PL):
#   irtgraph iif
#   irtgraph iif (q1-q4 q6-q9, lcolor(red) lpattern(dash)) (q5, lcolor(black) lwidth(thick)), legend(off)

test_that("IRT manual 026 irtgraph iif: example 1 curves and peak information", {
  res <- run_manual_example(
    c(
      'use "masc1.dta", clear',
      "irt 2pl q1-q9",
      'irtgraph iif, data("iif_data.dta", replace)',
      'graph export "ex1_iif.svg", replace',
      "irtgraph iif (q1-q4 q6-q9, lcolor(red) lpattern(dash)) (q5, lcolor(black) lwidth(thick)), legend(off)",
      'graph export "ex1_iif_styled.svg", replace'
    ),
    data = "masc1"
  )

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_plot_saved(res, "ex1_iif.svg")
  expect_manual_plot_saved(res, "ex1_iif_styled.svg")
  expect_manual_plots_distinct(res, c("ex1_iif.svg", "ex1_iif_styled.svg"))

  # For 2PL, max information of item q1 is a_1^2 / 4 = 1.615292^2 / 4 = 0.6523
  d <- haven::read_dta(file.path(res$workdir, "iif_data.dta"))
  expect_equal(nrow(d), 300L)
  expect_true(abs(max(d[[2]]) - (1.615292^2 / 4)) < 0.01)
})
