test_that("generate / gen creates typed variables with and without if qualifiers", {
  df <- data.frame(
    x = c(1, 2, 3, NA_real_, 5),
    s = c("a", "b", "c", "d", "e"),
    stringsAsFactors = FALSE
  )

  res <- run_do_string(
    c(
      'use "input.dta", clear',
      "generate byte flag = x >= 3 if !missing(x)",
      "gen int x_int = x * 10",
      "gen long x_long = x * 1000",
      "gen double x_dbl = x / 2",
      "gen x_flt = x + 0.5",
      'gen str8 tag = s + "_ok"',
      'save "out.dta", replace'
    ),
    input_df = df
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)
  expect_identical(res$status, 0L, info = res$output)

  expected <- df
  expected$flag <- c(0, 0, 1, NA_real_, 1)
  expected$x_int <- c(10, 20, 30, NA_real_, 50)
  expected$x_long <- c(1000, 2000, 3000, NA_real_, 5000)
  expected$x_dbl <- c(0.5, 1.0, 1.5, NA_real_, 2.5)
  expected$x_flt <- c(1.5, 2.5, 3.5, NA_real_, 5.5)
  expected$tag <- c("a_ok", "b_ok", "c_ok", "d_ok", "e_ok")

  expect_dta_matches_df(file.path(res$workdir, "out.dta"), expected)
})

test_that("generate fails on duplicate variable name and creates 0-obs variable when memory is empty", {
  df <- data.frame(x = c(1, 2))

  res_dup <- run_do_string(
    c(
      'use "input.dta", clear',
      "gen x = 1"
    ),
    input_df = df
  )
  on.exit(unlink(res_dup$workdir, recursive = TRUE), add = TRUE)
  expect_true(res_dup$status != 0L)
  expect_match(res_dup$output, "already defined", ignore.case = TRUE)

  # In Stata [D] generate, `gen y = 1` with empty memory creates a 0-observation dataset.
  res_nodata <- run_do_string(c("gen y = 1", "assert _N == 0 & c(k) == 1"))
  on.exit(unlink(res_nodata$workdir, recursive = TRUE), add = TRUE)
  expect_equal(res_nodata$status, 0L)
})

test_that("replace modifies matching rows and preserves non-matching rows", {
  df <- data.frame(
    x = c(10, 20, -5, 999, NA_real_),
    y = c(1, 2, 3, 4, 5)
  )

  res <- run_do_string(
    c(
      'use "input.dta", clear',
      "replace x = . if x < 0 | x > 100",
      "replace y = y * 2 if !missing(x)",
      'save "out.dta", replace'
    ),
    input_df = df
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)
  expect_identical(res$status, 0L, info = res$output)

  expected <- data.frame(
    x = c(10, 20, NA_real_, NA_real_, NA_real_),
    y = c(2, 4, 3, 4, 5)
  )
  expect_dta_matches_df(file.path(res$workdir, "out.dta"), expected)
})

test_that("replace fails on unknown variable", {
  df <- data.frame(x = c(1, 2))
  res <- run_do_string(
    c(
      'use "input.dta", clear',
      "replace nonexistent = 5"
    ),
    input_df = df
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)
  expect_true(res$status != 0L)
  expect_match(res$output, "not found", ignore.case = TRUE)
})
