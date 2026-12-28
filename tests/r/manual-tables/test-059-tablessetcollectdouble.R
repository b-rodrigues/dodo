# Stata 19 Customizable Tables and Collected Results Reference Manual — set collect double
# https://www.stata.com/manuals/tablessetcollect_double.pdf
#
# Remarks examples:
#   . set collect_double off
#   . set collect_double off, permanently
#   . display c(collect_double)
# The default setting is on, which saves numeric values using double precision.

test_that("setcollectdouble: off, permanently, and display match the manual example", {
  res <- run_manual_example(
    c(
      'display "INITIAL=" c(collect_double)',
      "set collect_double off",
      'display "OFF=" c(collect_double)',
      "set collect_double off, permanently",
      'display "PERM=" c(collect_double)',
      "display c(collect_double)"
    )
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_equal(tolower(manual_tag(res, "INITIAL")), "on")
  expect_equal(tolower(manual_tag(res, "OFF")), "off")
  expect_equal(tolower(manual_tag(res, "PERM")), "off")
})
