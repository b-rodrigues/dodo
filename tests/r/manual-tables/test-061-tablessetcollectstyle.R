# Stata 19 Customizable Tables and Collected Results Reference Manual — set collect style
# https://www.stata.com/manuals/tablessetcollect_style.pdf
#
# Remarks:
#   . display c(collect_style)
# The default setting is default, meaning collect uses style-default.stjson.

test_that("setcollectstyle: default setting changes to a named style and resets", {
  res <- run_manual_example(
    c(
      'display "INITIAL=" c(collect_style)',
      "set collect_style table",
      'display "TABLE=" c(collect_style)',
      "set collect style default",
      'display "DEFAULT=" c(collect_style)'
    )
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_equal(manual_tag(res, "INITIAL"), "default")
  expect_equal(manual_tag(res, "TABLE"), "table")
  expect_equal(manual_tag(res, "DEFAULT"), "default")
})
