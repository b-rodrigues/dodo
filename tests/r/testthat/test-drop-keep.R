test_that("drop varlist removes specified variables and preserves remaining order", {
  df <- data.frame(a = c(1, 2), b = c(3, 4), c = c(5, 6), d = c(7, 8))

  res <- run_do_string(
    c(
      'use "input.dta", clear',
      "drop b d",
      'save "out.dta", replace'
    ),
    input_df = df
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)
  expect_identical(res$status, 0L, info = res$output)

  expected <- df[, c("a", "c")]
  expect_dta_matches_df(file.path(res$workdir, "out.dta"), expected)
})

test_that("drop if follows Stata missing-value ordering (. > finite numbers)", {
  df <- data.frame(
    id = c(1, 2, 3, 4),
    x = c(5, 15, NA_real_, 8)
  )

  # In Stata, missing (.) is greater than any finite number, so x > 10 drops
  # both 15 AND missing.
  res <- run_do_string(
    c(
      'use "input.dta", clear',
      "drop if x > 10",
      'save "out.dta", replace'
    ),
    input_df = df
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)
  expect_identical(res$status, 0L, info = res$output)

  expected <- data.frame(id = c(1, 4), x = c(5, 8))
  expect_dta_matches_df(file.path(res$workdir, "out.dta"), expected)
})

test_that("keep varlist and keep if filter columns and observations accurately", {
  df <- data.frame(
    id = c(1, 2, 3, 4, 5),
    score = c(50, 80, NA_real_, 90, 40),
    extra = c(9, 9, 9, 9, 9)
  )

  res <- run_do_string(
    c(
      'use "input.dta", clear',
      "keep id score",
      "keep if score >= 80 & !missing(score)",
      'save "out.dta", replace'
    ),
    input_df = df
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)
  expect_identical(res$status, 0L, info = res$output)

  expected <- data.frame(id = c(2, 4), score = c(80, 90))
  expect_dta_matches_df(file.path(res$workdir, "out.dta"), expected)
})

test_that("drop and keep error on unknown variables", {
  df <- data.frame(a = c(1, 2))

  res_drop <- run_do_string(
    c('use "input.dta", clear', "drop missing_var"),
    input_df = df
  )
  on.exit(unlink(res_drop$workdir, recursive = TRUE), add = TRUE)
  expect_true(res_drop$status != 0L)

  res_keep <- run_do_string(
    c('use "input.dta", clear', "keep missing_var"),
    input_df = df
  )
  on.exit(unlink(res_keep$workdir, recursive = TRUE), add = TRUE)
  expect_true(res_keep$status != 0L)
})
