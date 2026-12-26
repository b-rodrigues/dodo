# Stata 19 Base Reference Manual — smooth
# https://www.stata.com/manuals/rsmooth.pdf
#
#   drop _all
#   set obs 10
#   set seed 123456789
#   generate time = _n
#   label variable time "Time"
#   generate x = _n^3 - 10*_n^2 + 5*_n
#   label variable x "Signal"
#   generate z = x + 50*rnormal()
#   label variable z "Observed series"
#   scatter x z time, c(l .) m(i o) ytitle("")
#   smooth 4253eh,twice z, gen(sz)
#   label variable sz "Smoothed series"
#   scatter x z time, c(l . l) m(i o i) ytitle("") || scatter sz time, c(l . l) m(i o i) ytitle("") clpattern(dash_dot)

test_that("smooth: manual example output", {
  res <- run_manual_example(
    c(
      "drop _all",
      "set obs 10",
      "set seed 123456789",
      "generate time = _n",
      "label variable time \"Time\"",
      "generate x = _n^3 - 10*_n^2 + 5*_n",
      "label variable x \"Signal\"",
      "generate z = x + 50*rnormal()",
      "label variable z \"Observed series\"",
      "scatter x z time, c(l .) m(i o) ytitle(\"\")",
      "smooth 4253eh,twice z, gen(sz)",
      "label variable sz \"Smoothed series\"",
      "scatter x z time, c(l . l) m(i o i) ytitle(\"\") || scatter sz time, c(l . l) m(i o i) ytitle(\"\") clpattern(dash_dot)",
      "count if !missing(sz)",
      'display "SZ_N=" r(N)',
      "graph export smooth.svg, replace"
    )
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_equal(manual_num(res, "SZ_N"), 10)
  expect_manual_plot_saved(res, "smooth.svg")
})

