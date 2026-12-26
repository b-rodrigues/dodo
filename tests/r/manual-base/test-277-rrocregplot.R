# Stata 19 Base Reference Manual — rocregplot
# https://www.stata.com/manuals/rrocregplot.pdf
#
# Examples covered:
#   Example 1: nnhs probit ctrlcov/roccov cluster + rocregplot at1/at2/at3
#   Example 4: hanley nonparametric ROC (noboot, exact AUC = .8407708) + rocregplot

test_that("rocregplot Ex 1: nnhs probit ROC plot at1/at2/at3", {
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
  svg <- paste(readLines(file.path(res$workdir, "rocregplot.svg"), warn = FALSE), collapse = "\n")
  expect_true(grepl("<path d=\"M ", svg, fixed = TRUE), info = "rocregplot.svg missing ROC path")
  expect_true(grepl("1 - Specificity", svg, fixed = TRUE), info = "rocregplot.svg missing x-axis title")
})

test_that("rocregplot Ex 4: hanley nonparametric ROC exact AUC and plot", {
  res <- run_manual_example(
    c(
      'use "hanley.dta", clear',
      "rocreg disease rating, noboot",
      "rocregplot",
      "graph export hanley_roc.svg, replace"
    ),
    data = c("hanley")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "Number\\s+of\\s+obs\\s+=\\s+109")
  expect_manual_output_match(res, "AUC\\s+\\.8407708")
  expect_manual_plot_saved(res, "hanley_roc.svg")
  svg <- paste(readLines(file.path(res$workdir, "hanley_roc.svg"), warn = FALSE), collapse = "\n")
  expect_true(grepl("<path d=\"M ", svg, fixed = TRUE), info = "hanley_roc.svg missing ROC path")
})
