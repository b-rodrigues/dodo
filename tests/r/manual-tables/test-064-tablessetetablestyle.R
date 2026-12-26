# Stata 19 Customizable Tables and Collected Results Reference Manual — set etable style
# https://www.stata.com/manuals/tablessetetable_style.pdf
#
# Remarks:
#   . display c(etable_style)
# The default setting is etable, meaning etable uses style-etable.stjson.

test_that("setetablestyle: default and named style settings are reported", {
  res <- run_manual_example(
    c(
      'display "INITIAL=" c(etable_style)',
      "set etable_style anova",
      'display "ANOVA=" c(etable_style)',
      "set etable style etable",
      'display "DEFAULT=" c(etable_style)'
    )
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_equal(manual_tag(res, "INITIAL"), "etable")
  expect_equal(manual_tag(res, "ANOVA"), "anova")
  expect_equal(manual_tag(res, "DEFAULT"), "etable")
})
