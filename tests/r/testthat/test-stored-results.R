test_that("summarize stores exact r() scalars usable in expressions, local, assert, and display", {
  # Values: 10, 20, 30, missing
  # Expected from [R] summarize:
  #   N = 3, sum_w = 3, sum = 60, mean = 20, Var = 100, sd = 10, min = 10, max = 30
  df <- data.frame(x = c(10, 20, 30, NA_real_))

  res <- run_do_string(
    c(
      'qui use "input.dta", clear',
      "qui summarize x",
      "assert r(N) == 3",
      "assert r(sum_w) == 3",
      "assert r(sum) == 60",
      "assert r(mean) == 20",
      "assert r(Var) == 100",
      "assert r(sd) == 10",
      "assert r(min) == 10",
      "assert r(max) == 30",
      "assert missing(r(nonexistent))",
      "gen double z = (x - r(mean)) / r(sd)",
      "display r(mean)",
      'qui save "out.dta", replace'
    ),
    input_df = df,
    quiet = FALSE
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)
  expect_identical(res$status, 0L, info = res$output)
  expect_identical(trimws(res$lines), "20")

  expected <- data.frame(
    x = c(10, 20, 30, NA_real_),
    z = c(-1, 0, 1, NA_real_)
  )
  expect_dta_matches_df(file.path(res$workdir, "out.dta"), expected)
})

test_that("summarize handles N == 1, N == 0, meanonly, and multiple variables per [R] summarize", {
  df <- data.frame(
    single = c(42, NA_real_, NA_real_),
    empty = c(NA_real_, NA_real_, NA_real_),
    y = c(2, 4, 6)
  )

  # N == 1: mean/min/max/sum = 42, Var and sd are missing (N - 1 == 0)
  res_one <- run_do_string(
    c(
      'qui use "input.dta", clear',
      "qui summarize single",
      "assert r(N) == 1",
      "assert r(sum_w) == 1",
      "assert r(mean) == 42",
      "assert r(min) == 42",
      "assert r(max) == 42",
      "assert r(sum) == 42",
      "assert missing(r(Var))",
      "assert missing(r(sd))"
    ),
    input_df = df
  )
  on.exit(unlink(res_one$workdir, recursive = TRUE), add = TRUE)
  expect_identical(res_one$status, 0L, info = res_one$output)

  # N == 0: r(N) == 0, r(sum_w) == 0, mean/min/max/sd/Var/sum are missing
  res_zero <- run_do_string(
    c(
      'qui use "input.dta", clear',
      "qui summarize empty",
      "assert r(N) == 0",
      "assert r(sum_w) == 0",
      "assert missing(r(mean))",
      "assert missing(r(min))",
      "assert missing(r(max))",
      "assert missing(r(sd))",
      "assert missing(r(Var))"
    ),
    input_df = df
  )
  on.exit(unlink(res_zero$workdir, recursive = TRUE), add = TRUE)
  expect_identical(res_zero$status, 0L, info = res_zero$output)

  # meanonly suppresses output, stores N/sum_w/mean/min/max/sum, omits sd/Var
  res_meanonly <- run_do_string(
    c(
      'qui use "input.dta", clear',
      "summarize y, meanonly",
      "assert r(N) == 3",
      "assert r(mean) == 4",
      "assert r(min) == 2",
      "assert r(max) == 6",
      "assert r(sum) == 12",
      "assert missing(r(sd))",
      "assert missing(r(Var))"
    ),
    input_df = df,
    quiet = FALSE
  )
  on.exit(unlink(res_meanonly$workdir, recursive = TRUE), add = TRUE)
  expect_identical(res_meanonly$status, 0L, info = res_meanonly$output)
  expect_identical(length(res_meanonly$lines), 0L)

  # Multiple variables: r() holds the last variable's statistics
  res_multi <- run_do_string(
    c(
      'qui use "input.dta", clear',
      "qui summarize single y",
      "assert r(N) == 3",
      "assert r(mean) == 4"
    ),
    input_df = df
  )
  on.exit(unlink(res_multi$workdir, recursive = TRUE), add = TRUE)
  expect_identical(res_multi$status, 0L, info = res_multi$output)
})

test_that("count stores r(N) and clears previous r() scalars per [D] count", {
  df <- data.frame(x = c(1, 5, 10, NA_real_, 20))

  res <- run_do_string(
    c(
      'qui use "input.dta", clear',
      "qui summarize x",
      "assert r(mean) == 9",
      "qui count if x >= 5 & !missing(x)",
      "assert r(N) == 3",
      "assert missing(r(mean))",
      "display r(N)"
    ),
    input_df = df,
    quiet = FALSE
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)
  expect_identical(res$status, 0L, info = res$output)
  expect_identical(trimws(res$lines), "3")
})

test_that("tabulate stores r(N) and r(r) and respects , missing per [R] tabulate oneway", {
  df <- data.frame(g = c(1, 2, 1, NA_real_, 2, 2))

  # Default tabulate excludes missing values: 5 non-missing obs, 2 categories
  res_default <- run_do_string(
    c(
      'qui use "input.dta", clear',
      "qui tabulate g",
      "assert r(N) == 5",
      "assert r(r) == 2"
    ),
    input_df = df
  )
  on.exit(unlink(res_default$workdir, recursive = TRUE), add = TRUE)
  expect_identical(res_default$status, 0L, info = res_default$output)

  # With , missing: 6 total obs, 3 categories (1, 2, .)
  res_missing <- run_do_string(
    c(
      'qui use "input.dta", clear',
      "qui tabulate g, missing",
      "assert r(N) == 6",
      "assert r(r) == 3"
    ),
    input_df = df
  )
  on.exit(unlink(res_missing$workdir, recursive = TRUE), add = TRUE)
  expect_identical(res_missing$status, 0L, info = res_missing$output)
})

test_that("display evaluates scalar expressions and string/expression combinations", {
  res <- run_do_string(
    c(
      "display 2 + 2",
      "display -2^2",
      'display "result=" 3 * 4'
    ),
    quiet = FALSE
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)
  expect_identical(res$status, 0L, info = res$output)
  expect_identical(trimws(res$lines), c("4", "-4", "result=12"))
})
