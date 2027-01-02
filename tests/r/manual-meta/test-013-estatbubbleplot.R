# Stata 19 Meta-Analysis Reference Manual — estat bubbleplot
# https://www.stata.com/manuals/metaestatbubbleplot.pdf
#
# Examples 1-4: basic bubble plot, reweighted bubbles, mlabel() & addplot(),
# and mlabvpos() / custom legend().

test_that("estat bubbleplot examples 1-4: basic, reweighted, addplot, mlabvpos", {
  res <- run_manual_example(
    c(
      'use "bcgset.dta", clear',
      "meta regress latitude_c",
      "estat bubbleplot",
      'graph export "bubble_ex1.svg", replace',
      "estat bubbleplot, reweighted",
      'graph export "bubble_ex2.svg", replace',
      "estat bubbleplot, mlabel(trial)",
      'graph export "bubble_ex3a.svg", replace',
      "local opts msymbol(none) mlabel(trial) mlabcolor(stblue) legend(order(1 2 3))",
      'estat bubbleplot, addplot(scatter _meta_es latitude_c, `opts\' mlabpos(2))',
      'graph export "bubble_ex3b.svg", replace',
      "generate byte pos = 2",
      "quietly replace pos = 9 in 10/13",
      "quietly replace pos = 6 if inlist(trial,1,2,5)",
      'estat bubbleplot, addplot(scatter _meta_es latitude_c, mlabvpos(pos) mlabgap(*2) `opts\')',
      'graph export "bubble_ex4a.svg", replace',
      "local legopts legend(ring(0) position(2) size(small) symxsize(*0.3) region(lcolor(black)))",
      'estat bubbleplot, addplot(scatter _meta_es latitude_c if inlist(trial,7,12,13), mlabvpos(pos) mlabgap(*2) `opts\') `legopts\'',
      'graph export "bubble_ex4b.svg", replace'
    ),
    data = "bcgset"
  )

  expect_identical(res$status, 0L, info = res$output)
  for (fn in c("bubble_ex1.svg", "bubble_ex2.svg", "bubble_ex3a.svg", "bubble_ex3b.svg", "bubble_ex4a.svg", "bubble_ex4b.svg")) {
    expect_manual_plot_saved(res, fn)
  }
})
