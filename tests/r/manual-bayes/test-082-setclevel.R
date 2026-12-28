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
      'display "SC_REPLAY_CLEVEL=" e(clevel)',
      "set clevel 95",
      'display "SC_RESET=" c(clevel)'
    )
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_bayes_fit_header(res, n_obs = 74)
  expect_manual_output_match(res, "95% cred\\. interval")
  expect_manual_output_match(res, "90% cred\\. interval")
  expect_manual_bayes_mean(res, "^\\s*_cons\\s+", 21.30364, 0.6429995)
  expect_equal(manual_num(res, "SC_INITIAL"), 95)
  expect_equal(manual_num(res, "SC_SET"), 90)
  expect_equal(manual_num(res, "SC_REPLAY_CLEVEL"), 90)
  expect_equal(manual_num(res, "SC_RESET"), 95)
})
