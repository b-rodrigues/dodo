# Stata 19 Customizable Tables and Collected Results Reference Manual — set etable style
# https://www.stata.com/manuals/tablessetetable_style.pdf
#
# Remarks examples:
#   . collect style save tabstyle.stjson
#   . set etable_style tabstyle
#   . display c(etable_style)
# The default setting is etable.

test_that("setetablestyle: save style, set etable_style, and display match the manual", {
  res <- run_manual_example(
    c(
      'use "auto.dta", clear',
      "collect clear",
      "summarize mpg",
      "collect get r(mean), tags(dim1[a])",
      'display "INITIAL=" c(etable_style)',
      "collect style save tabstyle.stjson",
      "set etable_style tabstyle",
      'display "SET=" c(etable_style)',
      "display c(etable_style)",
      "set etable_style etable",
      'display "DEFAULT=" c(etable_style)'
    )
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_equal(manual_tag(res, "INITIAL"), "etable")
  expect_true(file.exists(file.path(res$workdir, "tabstyle.stjson")))
  expect_equal(manual_tag(res, "SET"), "tabstyle")
  expect_equal(manual_tag(res, "DEFAULT"), "etable")
})
