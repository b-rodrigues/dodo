# Stata 19 Base Reference Manual — estimates save
# https://www.stata.com/manuals/restimatessave.pdf
#
# Examples from the entry save a model, append a second model to the same
# .ster file, load a numbered result set, and exercise e(sample):
#   use auto
#   regress mpg weight displ if foreign
#   estimates save mymodels
#   regress mpg weight displ if !foreign
#   estimates save mymodels, append
#   estimates use mymodels, number(2)
#   summarize mpg if e(sample)
#   estimates esample: mpg weight displ if foreign
#   estimates esample
#   estimates esample: mpg weight displ if foreign   // error: already set
#   estimates esample: mpg weight displ if foreign, replace

test_that("estimates save: manual save, append, use number, and esample workflow", {
  res <- run_manual_example(
    c(
      'use "auto.dta", clear',
      "regress mpg weight displ if foreign",
      "estimates save mymodels, replace",
      "regress mpg weight displ if !foreign",
      "estimates save mymodels, append",
      "estimates use mymodels, number(2)",
      'display "USED_N=" e(N)',
      "summarize mpg if e(sample)",
      'display "ES_INITIAL_N=" r(N)',
      "estimates esample",
      'display "WHO_INITIAL=" r(who)',
      "estimates esample: mpg weight displ if foreign",
      "estimates esample",
      'display "WHO_USER=" r(who)',
      "summarize mpg if e(sample)",
      'display "ES_RESET_N=" r(N)',
      "capture noisily estimates esample: mpg weight displ if foreign",
      'display "ES_RC=" _rc',
      "estimates esample: mpg weight displ if foreign, replace",
      "estimates esample",
      'display "WHO_REPLACED=" r(who)'
    )
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)

  expect_manual_output_match(res, "file mymodels\\.ster saved")
  expect_manual_output_match(res, "Variable\\s+Obs\\s+Mean\\s+Std\\. dev\\.\\s+Min\\s+Max")
  expect_manual_output_match(res, "mpg\\s+0\\s*$")
  expect_manual_output_match(res, "e\\(sample\\) not set \\(0 assumed\\)")
  expect_manual_output_match(res, "e\\(sample\\) set by user")
  expect_manual_output_match(res, "no; e\\(sample\\) already set")
  expect_manual_output_match(res, "r\\(322\\)")

  # Loading the second appended result set restores e(N) but clears e(sample).
  expect_equal(manual_num(res, "USED_N"), 52)
  expect_equal(manual_num(res, "ES_INITIAL_N"), 0)
  expect_identical(manual_tag(res, "WHO_INITIAL"), "zero'd")
  expect_identical(manual_tag(res, "WHO_USER"), "user")
  expect_equal(manual_num(res, "ES_RESET_N"), 22)
  expect_equal(manual_num(res, "ES_RC"), 322)
  expect_identical(manual_tag(res, "WHO_REPLACED"), "user")
})

test_that("estimates save: R oracle confirms saved models and foreign sample size", {
  a <- as.data.frame(manual_auto_df())
  foreign <- as.numeric(a$foreign)
  expect_equal(sum(foreign == 1), 22)
  expect_equal(sum(foreign == 0), 52)

  fit_foreign <- lm(mpg ~ weight + displacement, data = a[foreign == 1, ])
  fit_domestic <- lm(mpg ~ weight + displacement, data = a[foreign == 0, ])
  expect_equal(unname(coef(fit_foreign)),
               c(44.669699, 0.004756196, -0.277916448), tolerance = 5e-5)
  expect_equal(unname(coef(fit_domestic)),
               c(39.475393, -0.005813013, -0.001566191), tolerance = 5e-5)
})
