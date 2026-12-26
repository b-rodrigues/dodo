# Stata 19 Customizable Tables and Collected Results Reference Manual — set dtable style
# https://www.stata.com/manuals/tablessetdtable_style.pdf
#
# Remarks examples:
#   . collect style save tabstyle.stjson
#   . set dtable_style tabstyle
#   . display c(dtable_style)
# The default setting is dtable.

test_that("setdtablestyle: save style, set dtable_style, and display match the manual", {
  res <- run_manual_example(
    c(
      'use "auto.dta", clear',
      "collect clear",
      "summarize mpg",
      "collect get r(mean), tags(dim1[a])",
      'display "INITIAL=" c(dtable_style)',
      "collect style save tabstyle.stjson",
      "set dtable_style tabstyle",
      'display "SET=" c(dtable_style)',
      "display c(dtable_style)",
      "set dtable_style dtable",
      'display "DEFAULT=" c(dtable_style)'
    )
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_equal(manual_tag(res, "INITIAL"), "dtable")
  expect_true(file.exists(file.path(res$workdir, "tabstyle.stjson")))
  expect_equal(manual_tag(res, "SET"), "tabstyle")
  expect_equal(manual_tag(res, "DEFAULT"), "dtable")
})
