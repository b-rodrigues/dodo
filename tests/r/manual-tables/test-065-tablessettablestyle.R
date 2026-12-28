# Stata 19 Customizable Tables and Collected Results Reference Manual — set table style
# https://www.stata.com/manuals/tablessettable_style.pdf
#
# Remarks examples:
#   . collect style save tabstyle.stjson
#   . set table_style tabstyle
#   . display c(table_style)
# The default setting is table.

test_that("settablestyle: save style, set table_style, and display match the manual", {
  res <- run_manual_example(
    c(
      'use "auto.dta", clear',
      "collect clear",
      "summarize mpg",
      "collect get r(mean), tags(dim1[a])",
      'display "INITIAL=" c(table_style)',
      "collect style save tabstyle.stjson",
      "set table_style tabstyle",
      'display "SET=" c(table_style)',
      "display c(table_style)",
      "set table_style table",
      'display "DEFAULT=" c(table_style)'
    )
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_equal(manual_tag(res, "INITIAL"), "table")
  expect_true(file.exists(file.path(res$workdir, "tabstyle.stjson")))
  expect_equal(manual_tag(res, "SET"), "tabstyle")
  expect_equal(manual_tag(res, "DEFAULT"), "table")
})
