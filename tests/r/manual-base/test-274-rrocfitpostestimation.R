# Stata 19 Base Reference Manual — rocfitpostestimation
# https://www.stata.com/manuals/rrocfitpostestimation.pdf
#
#   rocplot, confband

test_that("rocfitpostestimation: manual example output", {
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
  expect_true(file.exists(file.path(res$workdir, "rocplot.svg")))
  expect_gt(file.info(file.path(res$workdir, "rocplot.svg"))$size, 0)
})

