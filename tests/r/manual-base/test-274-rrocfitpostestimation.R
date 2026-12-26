# Stata 19 Base Reference Manual — rocfit postestimation
# https://www.stata.com/manuals/rrocfitpostestimation.pdf
#
# Using lincom and test (p. 4):
#   use "hanley.dta", clear
#   rocfit disease rating
#   test intercept              (r(111): intercept not found)
#   test [intercept]_cons       (chi2(1) = 28.48, Prob > chi2 = 0.0000)
#
# Using rocplot — Example 1 (p. 4):
#   rocplot, confband

test_that("rocfitpostestimation: test intercept error and test [intercept]_cons", {
  res <- run_manual_example(
    c(
      'use "hanley.dta", clear',
      "rocfit disease rating",
      "capture noisily test intercept",
      'display "TEST_BAD_RC=" _rc',
      "test [intercept]_cons",
      'display "TEST_CHI2=" r(chi2)',
      'display "TEST_DF=" r(df)',
      'display "TEST_P=" r(p)'
    ),
    data = "hanley"
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_equal(manual_num(res, "TEST_BAD_RC"), 111)
  expect_manual_output_match(res, "intercept not found")

  expect_manual_output_match(res, "\\(\\s*1\\)\\s+\\[intercept\\]_cons\\s*=\\s*0")
  expect_manual_output_match(res, "chi2\\(\\s*1\\)\\s*=\\s+28\\.48")
  expect_manual_output_match(res, "Prob > chi2\\s*=\\s+0\\.0000")
  expect_equal(manual_num(res, "TEST_CHI2"), 28.48, tolerance = 5e-3)
  expect_equal(manual_num(res, "TEST_DF"), 1)
  expect_equal(manual_num(res, "TEST_P"), 0.0000, tolerance = 5e-5)
})

test_that("rocfitpostestimation: rocplot, confband output and SVG structure", {
  res <- run_manual_example(
    c(
      'use "hanley.dta", clear',
      "rocfit disease rating",
      "rocplot, confband",
      "graph export rocplot.svg, replace"
    ),
    data = "hanley"
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "Area under curve = 0\\.9113 se\\(area\\) = 0\\.0295")

  expect_manual_plot_saved(res, "rocplot.svg")
  svg <- paste(readLines(file.path(res$workdir, "rocplot.svg"), warn = FALSE), collapse = "\n")
  expect_true(grepl("<svg\\b", svg), info = "rocplot.svg missing <svg> root")
  expect_true(grepl("</svg>", svg, fixed = TRUE), info = "rocplot.svg missing closing </svg>")
  expect_true(grepl("<path\\b", svg), info = "rocplot.svg missing ROC curve path")
  expect_true(grepl("<polygon\\b|<path[^>]*fill-opacity|<path[^>]*opacity", svg), info = "rocplot.svg missing confidence band element")
  expect_true(grepl("<line\\b|<path\\b", svg), info = "rocplot.svg missing reference line")
  expect_true(grepl("Sensitivity", svg, fixed = TRUE), info = "rocplot.svg missing y-axis label 'Sensitivity'")
  expect_true(grepl("1 - specificity", svg, fixed = TRUE), info = "rocplot.svg missing x-axis label '1 - specificity'")
  expect_true(grepl("Area under curve = 0\\.9113", svg), info = "rocplot.svg missing AUC note")
  expect_true(grepl("se\\(area\\) = 0\\.0295", svg), info = "rocplot.svg missing se(area) note")
  expect_true(grepl(">0<", svg), info = "rocplot.svg missing 0 tick label")
  expect_true(grepl(">\\.?25<|>0\\.25<", svg), info = "rocplot.svg missing .25 tick label")
  expect_true(grepl(">\\.?5<|>0\\.5<|>0\\.50<", svg), info = "rocplot.svg missing .5 tick label")
  expect_true(grepl(">\\.?75<|>0\\.75<", svg), info = "rocplot.svg missing .75 tick label")
  expect_true(grepl(">1<", svg), info = "rocplot.svg missing 1 tick label")
})
