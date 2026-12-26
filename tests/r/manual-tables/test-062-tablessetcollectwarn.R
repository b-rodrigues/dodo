# Stata 19 Customizable Tables and Collected Results Reference Manual — set collect warn
# https://www.stata.com/manuals/tablessetcollect_warn.pdf
#
# Remarks examples:
#   . set collect_warn off
#   . set collect_warn off, permanently
#   . display c(collect_warn)
# The default setting is on.

test_that("setcollectwarn: off, permanently, and display match the manual example", {
  res <- run_manual_example(
    c(
      'display "INITIAL=" c(collect_warn)',
      "set collect_warn off",
      'display "OFF=" c(collect_warn)',
      "set collect_warn off, permanently",
      'display "PERM=" c(collect_warn)',
      "display c(collect_warn)"
    )
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_equal(tolower(manual_tag(res, "INITIAL")), "on")
  expect_equal(tolower(manual_tag(res, "OFF")), "off")
  expect_equal(tolower(manual_tag(res, "PERM")), "off")
})
