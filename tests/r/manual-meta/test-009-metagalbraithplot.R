# Stata 19 Meta-Analysis Reference Manual — meta galbraithplot
# https://www.stata.com/manuals/metametagalbraithplot.pdf
#
# Examples 1-3: basic Galbraith plot, custom legend, labeling trials with addplot().

test_that("meta galbraithplot examples 1-3", {
  res <- run_manual_example(
    c(
      'use "bcgset.dta", clear',
      "meta galbraithplot",
      'display "EX1_THETA=" r(theta)',
      'display "EX1_MODEL=" r(model)',
      'display "EX1_METHOD=" r(method)',
      'graph export "gal_ex1.svg", replace',
      "quietly meta update, nometashow",
      'meta galbraithplot, legend(symxsize(*0.4) position(12) ring(0) region(lcolor(black)))',
      'graph export "gal_ex2.svg", replace',
      "generate double precision = 1/_meta_se",
      "generate double zscore = _meta_es*precision",
      'local opts legend(order(1 3 4 5 "Low latitude" 6 "High latitude"))',
      'meta galbraithplot, msymbol(none) addplot(scatter zscore precision if latitude < 30, mlabel(trial) || scatter zscore precision if latitude >= 30, mlabel(trial)) `opts\'',
      'graph export "gal_ex3.svg", replace'
    ),
    data = "bcgset"
  )

  expect_identical(res$status, 0L, info = res$output)
  expect_true(is.finite(manual_num(res, "EX1_THETA")))
  expect_manual_plot_saved(res, "gal_ex1.svg")
  expect_manual_plot_saved(res, "gal_ex2.svg")
  expect_manual_plot_saved(res, "gal_ex3.svg")
})
