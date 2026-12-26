# Stata 19 Base Reference Manual — rocregplot
# https://www.stata.com/manuals/rrocregplot.pdf
#
#   use "nnhs.dta", clear
#   rocreg d y1, probit ctrlcov(currage male) ctrlmodel(linear) roccov(currage) cluster(id) bseed(56930) bsave(nnhs2y1, replace)
#   rocregplot, at1(currage=30) at2(currage=40) at3(currage=50)

test_that("rocregplot: manual example output", {
  res <- run_manual_example(
    c(
      'use "nnhs.dta", clear',
      "rocreg d y1, probit ctrlcov(currage male) ctrlmodel(linear) roccov(currage) cluster(id) bseed(56930) bsave(nnhs2y1, replace)",
      "rocregplot, at1(currage=30) at2(currage=40) at3(currage=50)",
      "graph export rocregplot.svg, replace"
    ),
    data = c("nnhs")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_plot_saved(res, "rocregplot.svg")
})
