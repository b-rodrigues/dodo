# Stata 19 Meta-Analysis Reference Manual — meta funnelplot
# https://www.stata.com/manuals/metametafunnelplot.pdf
#
# Examples 1-8: default SE funnel, random REML, invse, ylabel, contours(1 5 10),
# addplot(function ... horizontal), upper one-sided contours, by(week1).

test_that("meta funnelplot examples 1-8", {
  res <- run_manual_example(
    c(
      'use "nsaidsset.dta", clear',
      "meta funnelplot",
      'display "EX1_THETA=" r(theta)',
      'display "EX1_MODEL=" r(model)',
      'display "EX1_METRIC=" r(metric)',
      'graph export "fun_ex1.svg", replace',
      "meta funnelplot, random",
      'display "EX2_THETA=" r(theta)',
      'graph export "fun_ex2.svg", replace',
      "quietly meta update, nometashow",
      "meta funnelplot, metric(invse)",
      'graph export "fun_ex3.svg", replace',
      "meta funnelplot, metric(invse) ylabel(1 2 3)",
      'graph export "fun_ex4.svg", replace',
      "meta funnelplot, contours(1 5 10)",
      'display "EX5_THETA=" r(theta)',
      'graph export "fun_ex5.svg", replace',
      "scalar theta = r(theta)",
      'display "SUM_CHECK"',
      "meta summarize, common(invvariance) nostudies",
      "local opts horizontal range(0 1.6) lpattern(dash) lcolor(\"red\") legend(order(1 2 3 4 5 6) label(6 \"95% pseudo CI\"))",
      'meta funnel, contours(1 5 10) addplot(function theta-1.96*x, `opts\' || function theta+1.96*x, `opts\')',
      'graph export "fun_ex6.svg", replace',
      "meta funnelplot, contours(1 5 10, upper) xlabel(0(2)6)",
      'graph export "fun_ex7.svg", replace',
      'use "pupiliqset.dta", clear',
      "meta funnelplot, by(week1)",
      'graph export "fun_ex8.svg", replace'
    ),
    data = c("nsaidsset", "pupiliqset")
  )

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_num_approx(res, "EX1_THETA", 1.0604829, tol = 1e-4)
  expect_manual_num_approx(res, "EX5_THETA", 1.0604829, tol = 1e-4)
  sc <- manual_section(res, "SUM_CHECK")
  expect_manual_row_approx(sc, "^\\s*theta\\s+", c(1.060483, 0.0758709, 13.98, 0.000, 0.9117788, 1.209187), tol = 1e-4)
  for (fn in c("fun_ex1.svg", "fun_ex2.svg", "fun_ex3.svg", "fun_ex4.svg",
               "fun_ex5.svg", "fun_ex6.svg", "fun_ex7.svg", "fun_ex8.svg")) {
    expect_manual_plot_saved(res, fn)
  }
  svg3 <- paste(readLines(file.path(res$workdir, "fun_ex3.svg"), warn = FALSE), collapse = "\n")
  expect_true(grepl('class="funnel-ci-line"', svg3, fixed = TRUE))
  svg7 <- paste(readLines(file.path(res$workdir, "fun_ex7.svg"), warn = FALSE), collapse = "\n")
  expect_equal(length(gregexpr('class="funnel-contour"', svg7, fixed = TRUE)[[1]]), 3L)
  svg8 <- paste(readLines(file.path(res$workdir, "fun_ex8.svg"), warn = FALSE), collapse = "\n")
  expect_equal(length(gregexpr('class="funnel-facet"', svg8, fixed = TRUE)[[1]]), 2L)
})
