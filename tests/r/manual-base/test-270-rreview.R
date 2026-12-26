# Stata 19 Base Reference Manual — review
# https://www.stata.com/manuals/rreview.pdf
#
# Manual Example 1 populates the #review buffer with 20 lines and then displays
# them with:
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
      "regress, beta",
      "margins foreign",
      "generate gpmw = ((100/mpg)/weight)*1000",
      "summarize gpmw",
      "twoway scatter price gpmw",
      "regress gpmw i.foreign",
      "regress gpmw i.foreign, vce(robust)",
      "#review",
      "#review 15 2"
    )
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "^\\s*20\\s+use \"auto\\.dta\", clear$")
  expect_manual_output_match(res, "^\\s*14\\s+regress mpg weight i\\.foreign$")
  expect_manual_output_match(res, "^\\s*1\\s+#review$")
  expect_manual_output_match(res, "^\\s*15\\s+regress mpg weight i\\.foreign$")
  expect_manual_output_match(res, "^\\s*14\\s+generate gp100m = 100/mpg$")
})
