test_that("export delimited and import delimited round-trip CSV and TSV files accurately", {
  df <- data.frame(
    id = c(1, 2, 3),
    name = c("Alice", "Bob, Jr.", "Carol"),
    score = c(95.5, NA_real_, 82.0),
    stringsAsFactors = FALSE
  )

  res <- run_do_string(
    c(
      'qui use "input.dta", clear',
      'export delimited using "data.csv", replace',
      "clear",
      'import delimited "data.csv", clear',
      'qui save "reimported.dta", replace'
    ),
    input_df = df
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)
  expect_identical(res$status, 0L, info = res$output)

  actual <- haven::read_dta(file.path(res$workdir, "reimported.dta"))
  expect_identical(as.numeric(actual$id), c(1, 2, 3))
  expect_identical(as.character(actual$name), c("Alice", "Bob, Jr.", "Carol"))
  expect_identical(as.numeric(actual$score), c(95.5, NA_real_, 82.0))

  # Custom delimiter (semicolon) + if filter
  res_semi <- run_do_string(
    c(
      'qui use "input.dta", clear',
      'export delimited id score using "sub.txt" if id >= 2, replace delimiter(";")',
      'import delimited using "sub.txt", clear delimiters(";")',
      'qui save "sub.dta", replace'
    ),
    input_df = df
  )
  on.exit(unlink(res_semi$workdir, recursive = TRUE), add = TRUE)
  expect_identical(res_semi$status, 0L, info = res_semi$output)
  sub_df <- haven::read_dta(file.path(res_semi$workdir, "sub.dta"))
  expect_identical(as.numeric(sub_df$id), c(2, 3))
  expect_identical(as.numeric(sub_df$score), c(NA_real_, 82.0))
})

test_that("summarize, detail stores exact Stata percentiles (type 2), skewness, and kurtosis", {
  x <- c(1, 2, 3, 4, 5, 6, 7, 8, 9, 20)
  df <- data.frame(x = x)

  # Exact Stata [R] summarize formulas (R quantile type = 2, population moments m3/m2^1.5, m4/m2^2)
  m <- mean(x)
  m2 <- mean((x - m)^2)
  m3 <- mean((x - m)^3)
  m4 <- mean((x - m)^4)
  expected_skew <- m3 / (m2^(3 / 2))
  expected_kurt <- m4 / (m2^2)
  q <- quantile(x, probs = c(0.01, 0.05, 0.10, 0.25, 0.50, 0.75, 0.90, 0.95, 0.99), type = 2, names = FALSE)

  res <- run_do_string(
    c(
      'qui use "input.dta", clear',
      "qui summarize x, detail",
      "assert r(N) == 10",
      sprintf("assert abs(r(p1) - %.15f) < 1e-12", q[1]),
      sprintf("assert abs(r(p5) - %.15f) < 1e-12", q[2]),
      sprintf("assert abs(r(p10) - %.15f) < 1e-12", q[3]),
      sprintf("assert abs(r(p25) - %.15f) < 1e-12", q[4]),
      sprintf("assert abs(r(p50) - %.15f) < 1e-12", q[5]),
      sprintf("assert abs(r(p75) - %.15f) < 1e-12", q[6]),
      sprintf("assert abs(r(p90) - %.15f) < 1e-12", q[7]),
      sprintf("assert abs(r(p95) - %.15f) < 1e-12", q[8]),
      sprintf("assert abs(r(p99) - %.15f) < 1e-12", q[9]),
      sprintf("assert abs(r(skewness) - %.15f) < 1e-12", expected_skew),
      sprintf("assert abs(r(kurtosis) - %.15f) < 1e-12", expected_kurt)
    ),
    input_df = df
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)
  expect_identical(res$status, 0L, info = res$output)
})
