# Stata 19 Customizable Tables and Collected Results Reference Manual — set collect label
# https://www.stata.com/manuals/tablessetcollect_label.pdf
#
# Remarks:
#   . display c(collect_label)
# The default setting is default, meaning collect uses label-default.stjson.

test_that("setcollectlabel: default label setting is reported and can be reset", {
  res <- run_manual_example(
    c(
      'display "INITIAL=" c(collect_label)',
      "set collect label default",
      'display "AFTER=" c(collect_label)',
      "set collect_label default",
      'display "AFTER2=" c(collect_label)'
    )
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_equal(manual_tag(res, "INITIAL"), "default")
  expect_equal(manual_tag(res, "AFTER"), "default")
  expect_equal(manual_tag(res, "AFTER2"), "default")
})
