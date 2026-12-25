# Stata 19 Base Reference Manual — estimates selected
# https://www.stata.com/manuals/restimatesselected.pdf
#
# Example 1 compares two stored regressions on auto.dta:
#   regress mpg gear turn; estimates store small
#   regress mpg gear turn length; estimates store large
#   estimates selected small large
#   estimates selected small large, sort(names)
#   estimates selected small large, sort(names) display(coef)

test_that("estimates selected: manual example 1 comparison tables and stored results", {
  res <- run_manual_example(
    c(
      'use "auto.dta", clear',
      "regress mpg gear turn",
      "estimates store small",
      "regress mpg gear turn length",
      "estimates store large",
      "estimates selected small large",
      "estimates selected small large, sort(names)",
      "estimates selected small large, sort(names) display(coef)",
      'display "SEL_NAMES=" r(names)'
    )
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)

  expect_manual_output_match(res, "small\\s+large")
  expect_manual_output_match(res, "gear_ratio\\s+x\\s+x")
  expect_manual_output_match(res, "turn\\s+x\\s+x")
  expect_manual_output_match(res, "length\\s+x")
  expect_manual_output_match(res, "_cons\\s+x\\s+x")
  expect_manual_output_match(res, "Legend:")
  expect_manual_output_match(res, "x - estimated")

  # sort(names) moves length between gear_ratio and turn.
  expect_manual_output_match(res, "gear_ratio\\s+x\\s+x")
  expect_manual_output_match(res, "length\\s+x")
  expect_manual_output_match(res, "turn\\s+x\\s+x")

  # display(coef) replaces x's with the estimated coefficients.
  expect_manual_output_match(res, "gear_ratio\\s+3\\.032884\\s+1\\.35666")
  expect_manual_output_match(res, "length\\s+-\\s*\\.1665899")
  expect_manual_output_match(res, "turn\\s+-\\s*\\.7330502\\s+-\\s*\\.1219185")
  expect_manual_output_match(res, "_cons\\s+41\\.21801\\s+53\\.3487")

  expect_identical(manual_tag(res, "SEL_NAMES"), "small large")
})

test_that("estimates selected: R oracle confirms both stored OLS coefficient sets", {
  a <- as.data.frame(manual_auto_df())
  small <- lm(mpg ~ gear_ratio + turn, data = a)
  large <- lm(mpg ~ gear_ratio + turn + length, data = a)

  expect_equal(unname(coef(small)),
               c(41.218012, 3.032884, -0.7330502), tolerance = 5e-5)
  expect_equal(unname(coef(large)),
               c(53.348702, 1.35666, -0.1219185, -0.1665899),
               tolerance = 5e-5)
})
