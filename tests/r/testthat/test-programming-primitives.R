test_that("while loop executes with macro re-expansion, break, and continue", {
  res <- run_do_string(
    c(
      "local i = 1",
      "local sum = 0",
      "while `i' <= 6 {",
      "  if `i' == 3 {",
      "    local i = `i' + 1",
      "    continue",
      "  }",
      "  if `i' == 6 {",
      "    break",
      "  }",
      "  local sum = `sum' + `i'",
      "  local i = `i' + 1",
      "}",
      "display `sum'"
    ),
    quiet = FALSE
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)
  expect_identical(res$status, 0L, info = res$output)
  # 1 + 2 + 4 + 5 = 12
  expect_identical(trimws(res$lines), "12")
})

test_that("scalar define/drop and inline `=expr' / nested local macros work", {
  df <- data.frame(x = c(10, 20, 30))

  res <- run_do_string(
    c(
      'qui use "input.dta", clear',
      "scalar k = 2.5",
      "scalar define offset = 1",
      "assert k == 2.5",
      "gen double y = x * k + offset",
      "local a1 = 100",
      "local a2 = 200",
      "local idx = 2",
      "assert `a`idx'' == 200",
      "display `= 3 * 7'",
      "scalar drop offset",
      'qui save "out.dta", replace'
    ),
    input_df = df,
    quiet = FALSE
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)
  expect_identical(res$status, 0L, info = res$output)
  expect_identical(trimws(res$lines), "21")

  expected <- data.frame(x = c(10, 20, 30), y = c(26, 51, 76))
  expect_dta_matches_df(file.path(res$workdir, "out.dta"), expected)
})

test_that("tempfile and tempvar allocate usable temporary paths and variable names", {
  df <- data.frame(x = c(1, 2, 3))

  res <- run_do_string(
    c(
      'qui use "input.dta", clear',
      "tempfile saved_copy",
      "tempvar doubled",
      "gen double `doubled' = x * 2",
      "qui save \"`saved_copy'\", replace",
      "clear",
      "qui use \"`saved_copy'\", clear",
      "gen double out = `doubled' + 1",
      "drop `doubled'",
      'qui save "out.dta", replace'
    ),
    input_df = df
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)
  expect_identical(res$status, 0L, info = res$output)

  expected <- data.frame(x = c(1, 2, 3), out = c(3, 5, 7))
  expect_dta_matches_df(file.path(res$workdir, "out.dta"), expected)
})

test_that("_b[var] and _se[var] return exact OLS coefficients and standard errors", {
  df <- data.frame(
    y = c(5.1, 7.9, 11.2, 13.8, 17.1, 19.9),
    x = c(1, 2, 3, 4, 5, 6)
  )
  fit <- summary(lm(y ~ x, data = df))
  b_x <- coef(fit)["x", "Estimate"]
  se_x <- coef(fit)["x", "Std. Error"]
  b_cons <- coef(fit)["(Intercept)", "Estimate"]
  se_cons <- coef(fit)["(Intercept)", "Std. Error"]

  res <- run_do_string(
    c(
      'qui use "input.dta", clear',
      "qui regress y x",
      sprintf("assert abs(_b[x] - %.15f) < 1e-10", b_x),
      sprintf("assert abs(_se[x] - %.15f) < 1e-10", se_x),
      sprintf("assert abs(_b[_cons] - %.15f) < 1e-10", b_cons),
      sprintf("assert abs(_se[_cons] - %.15f) < 1e-10", se_cons)
    ),
    input_df = df
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)
  expect_identical(res$status, 0L, info = res$output)
})
