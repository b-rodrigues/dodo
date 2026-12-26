# Stata 19 Customizable Tables and Collected Results Reference Manual — set dtable style
# https://www.stata.com/manuals/tablessetdtable_style.pdf
#
# Remarks:
#   . display c(dtable_style)
# The default setting is dtable, meaning dtable uses style-dtable.stjson.

test_that("setdtablestyle: default and named style settings are reported", {
  res <- run_manual_example(
    c(
      'display "INITIAL=" c(dtable_style)',
      "set dtable_style anova",
      'display "ANOVA=" c(dtable_style)',
      "set dtable style dtable",
      'display "DEFAULT=" c(dtable_style)'
    )
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_equal(manual_tag(res, "INITIAL"), "dtable")
  expect_equal(manual_tag(res, "ANOVA"), "anova")
  expect_equal(manual_tag(res, "DEFAULT"), "dtable")
})
