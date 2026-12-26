# Stata 19 Customizable Tables and Collected Results Reference Manual — set collect double
# https://www.stata.com/manuals/tablessetcollect_double.pdf
#
# Remarks:
#   . set collect double off
#   . display c(collect_double)
# The default is on (double precision); off converts numeric values to single
# precision when collections are saved.

test_that("setcollectdouble: default on and off/on toggles as documented", {
  res <- run_manual_example(
    c(
      'display "INITIAL=" c(collect_double)',
      "set collect_double off",
      'display "OFF=" c(collect_double)',
      "set collect double off",
      'display "SYNTAX_OFF=" c(collect_double)',
      "set collect double on",
      'display "ON=" c(collect_double)'
    )
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_equal(tolower(manual_tag(res, "INITIAL")), "on")
  expect_equal(tolower(manual_tag(res, "OFF")), "off")
  expect_equal(tolower(manual_tag(res, "SYNTAX_OFF")), "off")
  expect_equal(tolower(manual_tag(res, "ON")), "on")
})
