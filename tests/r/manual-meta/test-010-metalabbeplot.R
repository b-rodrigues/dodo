# Stata 19 Meta-Analysis Reference Manual — meta labbeplot
# https://www.stata.com/manuals/metametalabbeplot.pdf
#
# Examples 1-3: basic L'Abbe plot, custom legend, labeling trials with addplot().

test_that("meta labbeplot examples 1-3", {
  res <- run_manual_example(
    c(
      'use "bcgset.dta", clear',
      "meta labbeplot",
      'display "EX1_THETA=" r(theta)',
      'display "EX1_XMIN=" r(xmin)',
      'display "EX1_XMAX=" r(xmax)',
      'display "EX1_YMIN=" r(ymin)',
      'display "EX1_YMAX=" r(ymax)',
      'graph export "labbe_ex1.svg", replace',
      "meta labbeplot, legend(symxsize(*0.6) position(10) ring(0) region(lcolor(black)))",
      'graph export "labbe_ex2.svg", replace',
      "generate double lnriskt = ln(npost/(npost + nnegt))",
      "generate double lnriskc = ln(nposc/(nposc + nnegc))",
      "local opts msymbol(none) mlabel(trial) mlabpos(6) mlabcolor(stblue)",
      'meta labbeplot, addplot(scatter lnriskt lnriskc, `opts\' legend(order(1 2 3)))',
      'graph export "labbe_ex3.svg", replace',
      "meta labbeplot, random(reml) reweighted",
      'graph export "labbe_re.svg", replace'
    ),
    data = "bcgset"
  )

  expect_identical(res$status, 0L, info = res$output)
  expect_true(is.finite(manual_num(res, "EX1_THETA")))
  expect_true(manual_num(res, "EX1_XMAX") > manual_num(res, "EX1_XMIN"))
  expect_true(manual_num(res, "EX1_YMAX") > manual_num(res, "EX1_YMIN"))
  for (fn in c("labbe_ex1.svg", "labbe_ex2.svg", "labbe_ex3.svg", "labbe_re.svg")) {
    expect_manual_plot_saved(res, fn)
  }
  svg1 <- paste(readLines(file.path(res$workdir, "labbe_ex1.svg"), warn = FALSE), collapse = "\n")
  expect_true(grepl('class="labbe-pooled-curve"', svg1, fixed = TRUE))
})
