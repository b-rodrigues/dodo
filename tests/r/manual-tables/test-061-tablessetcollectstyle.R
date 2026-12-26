# Stata 19 Customizable Tables and Collected Results Reference Manual — set collect style
# https://www.stata.com/manuals/tablessetcollect_style.pdf
#
# Remarks examples:
#   . collect style save mystyle.stjson
#   . set collect_style mystyle
#   . display c(collect_style)
# The default setting is default, meaning collect uses style-default.stjson.

test_that("setcollectstyle: save style, set collect_style, and display match the manual", {
  res <- run_manual_example(
    c(
      'use "auto.dta", clear',
      "collect clear",
      "summarize mpg",
      "collect get r(mean), tags(dim1[a])",
      'display "INITIAL=" c(collect_style)',
      "collect style save mystyle.stjson",
      "set collect_style mystyle",
      'display "SET=" c(collect_style)',
      "display c(collect_style)",
      "set collect_style default",
      'display "DEFAULT=" c(collect_style)'
    )
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_equal(manual_tag(res, "INITIAL"), "default")
  expect_true(file.exists(file.path(res$workdir, "mystyle.stjson")))
  expect_equal(manual_tag(res, "SET"), "mystyle")
  expect_equal(manual_tag(res, "DEFAULT"), "default")
})
