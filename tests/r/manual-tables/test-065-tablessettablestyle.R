# Stata 19 Customizable Tables and Collected Results Reference Manual — set table style
# https://www.stata.com/manuals/tablessettable_style.pdf
#
# Remarks:
#   . display c(table_style)
# The default setting is table, meaning table uses style-table.stjson.

test_that("settablestyle: default and named style settings are reported", {
  res <- run_manual_example(
    c(
      'display "INITIAL=" c(table_style)',
      "set table_style anova",
      'display "ANOVA=" c(table_style)',
      "set table style table",
      'display "DEFAULT=" c(table_style)'
    )
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_equal(manual_tag(res, "INITIAL"), "table")
  expect_equal(manual_tag(res, "ANOVA"), "anova")
  expect_equal(manual_tag(res, "DEFAULT"), "table")
})
