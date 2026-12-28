# Stata 19 Bayesian Analysis Reference Manual — set clevel
# https://www.stata.com/manuals/bayessetclevel.pdf
#
# Example 1:
#   use auto, clear
#   set seed 14
#   bayesmh mpg, likelihood(normal(30)) prior({mpg:_cons}, flat)
#   set clevel 90
#   bayesmh
# The replay shows a 90% credible interval, and c(clevel) tracks the setting.

test_that("Bayesian manual 082 setclevel: default credible level controls replay intervals", {
  res <- run_manual_example(
    c(
      'use "auto.dta", clear',
      "set seed 14",
      "bayesmh mpg, likelihood(normal(30)) prior({mpg:_cons}, flat)",
      'display "SC_INITIAL=" c(clevel)',
      "set clevel 90",
      'display "SC_SET=" c(clevel)',
      "bayesmh",
      "set clevel 95",
      'display "SC_RESET=" c(clevel)'
    ),
    data = "auto"
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_bayes_fit_header(res, n_obs = 74)
  expect_manual_output_match(res, "95% cred\\. interval")
  expect_manual_output_match(res, "90% cred\\. interval")
  expect_manual_bayes_mean(res, "^\\s*_cons\\s+", 21.30364, 0.6429995, occurrence = 1L)
  expect_manual_bayes_mean(res, "^\\s*_cons\\s+", 21.30364, 0.6429995, occurrence = 2L)
  cons_rows <- manual_all_row_numbers(res, "^\\s*_cons\\s+", min_cols = 6L)
  expect_equal(length(cons_rows), 2L)
  if (length(cons_rows) >= 2L) {
    expect_equal(cons_rows[[2]][1:4], cons_rows[[1]][1:4])
    expect_true(abs(cons_rows[[1]][[5]] - 20.03481) <= 0.1)
    expect_true(abs(cons_rows[[1]][[6]] - 22.5555) <= 0.1)
    expect_true(abs(cons_rows[[2]][[5]] - 20.24172) <= 0.1)
    expect_true(abs(cons_rows[[2]][[6]] - 22.35158) <= 0.1)
    expect_gt(cons_rows[[2]][[5]], cons_rows[[1]][[5]])
    expect_lt(cons_rows[[2]][[6]], cons_rows[[1]][[6]])
  }
  expect_equal(manual_num(res, "SC_INITIAL"), 95)
  expect_equal(manual_num(res, "SC_SET"), 90)
  expect_equal(manual_num(res, "SC_RESET"), 95)
})
