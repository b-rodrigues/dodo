# Stata 19 Customizable Tables and Collected Results Reference Manual — set collect label
# https://www.stata.com/manuals/tablessetcollect_label.pdf
#
# Remarks examples:
#   . collect label save mylabels.stjson
#   . set collect_label mylabels
#   . display c(collect_label)
# The default setting is default, meaning collect uses label-default.stjson.

test_that("setcollectlabel: save labels, set collect_label, and display match the manual", {
  res <- run_manual_example(
    c(
      'use "auto.dta", clear',
      "collect clear",
      "summarize mpg",
      "collect get r(mean), tags(dim1[a])",
      'display "INITIAL=" c(collect_label)',
      "collect label save mylabels.stjson",
      "set collect_label mylabels",
      'display "SET=" c(collect_label)',
      "display c(collect_label)",
      "set collect_label default",
      'display "DEFAULT=" c(collect_label)'
    )
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_equal(manual_tag(res, "INITIAL"), "default")
  expect_true(file.exists(file.path(res$workdir, "mylabels.stjson")))
  expect_equal(manual_tag(res, "SET"), "mylabels")
  expect_equal(manual_tag(res, "DEFAULT"), "default")
})
