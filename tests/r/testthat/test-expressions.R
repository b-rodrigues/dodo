test_that("arithmetic, precedence, division by zero, and missing propagation match Stata", {
  df <- data.frame(
    a = c(2, 4, NA_real_, 10),
    b = c(3, 0, 5, 2)
  )

  res <- run_do_string(
    c(
      'use "input.dta", clear',
      "gen double prec = a + b * 2",
      "gen double paren = (a + b) * 2",
      "gen double power = a ^ 2",
      "gen double divz = a / b",
      "gen double neg = -a",
      "gen double row_idx = _n",
      "gen double row_tot = _N",
      'save "out.dta", replace'
    ),
    input_df = df
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)
  expect_identical(res$status, 0L, info = res$output)

  expected <- df
  expected$prec <- c(8, 4, NA_real_, 14)
  expected$paren <- c(10, 8, NA_real_, 24)
  expected$power <- c(4, 16, NA_real_, 100)
  expected$divz <- c(2 / 3, NA_real_, NA_real_, 5)
  expected$neg <- c(-2, -4, NA_real_, -10)
  expected$row_idx <- c(1, 2, 3, 4)
  expected$row_tot <- c(4, 4, 4, 4)

  expect_dta_matches_df(file.path(res$workdir, "out.dta"), expected)
})

test_that("Stata comparison and logical operators handle missing values properly", {
  df <- data.frame(x = c(1, 5, NA_real_))

  res <- run_do_string(
    c(
      'use "input.dta", clear',
      "gen byte gt3 = x > 3",
      "gen byte eq_miss = x == .",
      "gen byte neq_tilde = x ~= 5",
      "gen byte not_flag = ~(x == 1)",
      "gen byte is_miss = missing(x)",
      'save "out.dta", replace'
    ),
    input_df = df
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)
  expect_identical(res$status, 0L, info = res$output)

  expected <- df
  expected$gt3 <- c(0, 1, 1) # . > 3 is true in Stata
  expected$eq_miss <- c(0, 0, 1)
  expected$neq_tilde <- c(1, 0, 1)
  expected$not_flag <- c(0, 1, 1)
  expected$is_miss <- c(0, 0, 1)

  expect_dta_matches_df(file.path(res$workdir, "out.dta"), expected)
})

test_that("built-in math and utility functions evaluate accurately", {
  df <- data.frame(
    x = c(4, -2.7, 0, NA_real_),
    y = c(9, 1.5, 2, 5)
  )

  res <- run_do_string(
    c(
      'use "input.dta", clear',
      "gen double f_ln = ln(x)",
      "gen double f_exp = exp(y)",
      "gen double f_sqrt = sqrt(x)",
      "gen double f_abs = abs(x)",
      "gen double f_floor = floor(x)",
      "gen double f_ceil = ceil(x)",
      "gen double f_int = int(x)",
      "gen double f_round1 = round(x)",
      "gen double f_round2 = round(y, 0.5)",
      "gen double f_min = min(x, y)",
      "gen double f_max = max(x, y)",
      "gen double f_cond = cond(x > 0 & !missing(x), x * 10, -1)",
      'save "out.dta", replace'
    ),
    input_df = df
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)
  expect_identical(res$status, 0L, info = res$output)

  expected <- df
  expected$f_ln <- c(log(4), NA_real_, NA_real_, NA_real_)
  expected$f_exp <- exp(df$y)
  expected$f_sqrt <- c(2, NA_real_, 0, NA_real_)
  expected$f_abs <- c(4, 2.7, 0, NA_real_)
  expected$f_floor <- c(4, -3, 0, NA_real_)
  expected$f_ceil <- c(4, -2, 0, NA_real_)
  expected$f_int <- c(4, -2, 0, NA_real_)
  expected$f_round1 <- c(4, -3, 0, NA_real_)
  expected$f_round2 <- c(9, 1.5, 2, 5)
  expected$f_min <- c(4, -2.7, 0, NA_real_)
  expected$f_max <- c(9, 1.5, 2, NA_real_)
  expected$f_cond <- c(40, -1, -1, -1)

  expect_dta_matches_df(
    file.path(res$workdir, "out.dta"),
    expected,
    tolerance = 1e-12
  )
})
