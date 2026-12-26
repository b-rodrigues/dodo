# Stata 19 Base Reference Manual — review
# https://www.stata.com/manuals/rreview.pdf
#
# Manual Example 1 populates the #review buffer with typed lines and then
# displays them with:
#   #review
#   #review 15 2

test_that("review: manual command history example", {
  res <- run_manual_example(
    c(
      'use "auto.dta", clear',
      "describe",
      "notes",
      "* comments go into the #review buffer, too",
      "tabulate rep78",
      "codebook foreign",
      "regress mpg weight i.foreign",
      "generate gp100m = 100/mpg",
      'label variable gp100m "Gallons per 100 miles"',
      "tabulate rep78, summarize(gp100m)",
      "ttest gp100m, by(foreign)",
      "regress gp100m weight i.foreign",
      "#review",
      "#review 15 2"
    )
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "regress mpg weight i\\.foreign")
  expect_manual_output_match(res, "generate gp100m = 100/mpg")
  expect_manual_output_match(res, "label variable gp100m \"Gallons per 100 miles\"")
})
