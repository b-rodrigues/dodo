# Stata 19 Base Reference Manual — estimates store
# https://www.stata.com/manuals/restimatesstore.pdf
#
# Remarks demonstrate storing a regression in memory, restoring it later, and
# managing the stored estimates:
#   regress mpg weight displ
#   estimates store myreg
#   regress mpg weight displ if foreign
#   estimates restore myreg
#   estimates dir
#   estimates drop myreg
#   estimates clear

test_that("estimates store: manual store, restore, dir, drop, and clear behavior", {
  res <- run_manual_example(
    c(
      'use "auto.dta", clear',
      "regress mpg weight displ",
      "estimates store myreg",
      "regress mpg weight displ if foreign",
      "estimates restore myreg",
      'display "RESTORED_N=" e(N)',
      'display "RESTORED_BWEIGHT=" _b[weight]',
      'display "RESTORED_BDISPL=" _b[displacement]',
      "estimates query",
      "estimates dir",
      'display "DIR1_NAMES=" r(names)',
      "estimates drop myreg",
      "estimates dir",
      'display "DIR2_NAMES=" r(names)',
      'display "ACTIVE_BWEIGHT=" _b[weight]',
      "estimates store m1",
      "estimates store m2",
      "estimates clear",
      "estimates dir",
      'display "DIR3_NAMES=" r(names)',
      'display "ACTIVE_AFTER_CLEAR_N=" e(N)'
    )
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)

  expect_equal(manual_num(res, "RESTORED_N"), 74)
  expect_equal(manual_num(res, "RESTORED_BWEIGHT"), -0.00656711, tolerance = 5e-8)
  expect_equal(manual_num(res, "RESTORED_BDISPL"), 0.00528078, tolerance = 5e-8)

  # estimates dir reports stored names in r(names).
  expect_identical(manual_tag(res, "DIR1_NAMES"), "myreg")
  expect_identical(manual_tag(res, "DIR2_NAMES"), "")

  # Dropping and clearing stored estimates must not disturb active estimates.
  expect_equal(manual_num(res, "ACTIVE_BWEIGHT"), -0.00656711, tolerance = 5e-8)
  expect_identical(manual_tag(res, "DIR3_NAMES"), "")
  expect_equal(manual_num(res, "ACTIVE_AFTER_CLEAR_N"), 74)
})

test_that("estimates store: R oracle confirms the stored and restored OLS fit", {
  a <- as.data.frame(manual_auto_df())
  fit <- lm(mpg ~ weight + displacement, data = a)
  expect_equal(unname(coef(fit)),
               c(40.084522, -0.00656711, 0.00528078), tolerance = 5e-5)
  expect_equal(nobs(fit), 74)
})
