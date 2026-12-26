# Stata 19 Customizable Tables and Collected Results Reference Manual — set collect warn
# https://www.stata.com/manuals/tablessetcollect_warn.pdf
#
# Remarks:
#   . set collect_warn off
#   . display c(collect_warn)
# The default is on; off suppresses notes about unrecognized collection tags.

test_that("setcollectwarn: default on and off/on toggles as documented", {
  res <- run_manual_example(
    c(
      'display "INITIAL=" c(collect_warn)',
      "set collect_warn off",
      'display "OFF=" c(collect_warn)',
      "set collect warn off",
      'display "SYNTAX_OFF=" c(collect_warn)',
      "set collect warn on",
      'display "ON=" c(collect_warn)'
    )
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_equal(tolower(manual_tag(res, "INITIAL")), "on")
  expect_equal(tolower(manual_tag(res, "OFF")), "off")
  expect_equal(tolower(manual_tag(res, "SYNTAX_OFF")), "off")
  expect_equal(tolower(manual_tag(res, "ON")), "on")
})
