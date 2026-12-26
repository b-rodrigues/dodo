# Stata 19 Base Reference Manual — jackknife
# https://www.stata.com/manuals/rjackknife.pdf
#
# Example 1 shows that the jackknife SE of the mean equals ci means:
#   jackknife r(mean), double: summarize mpg
#   ci means mpg
# Example 2 jackknifes the standard deviation of 11 input values and keeps
# pseudovalues:
#   jackknife sd=r(sd), rclass keep: summarize x
# Example 3 repeats for auto mpg; Example 4 collects sd and skewness;
# Example 5 jackknifes regression coefficients.

test_that("jackknife: manual example 1 jackknife mean matches ci means", {
  res <- run_manual_example(
    c(
      'use "auto.dta", clear',
      "jackknife r(mean), double: summarize mpg",
      "ci means mpg"
    )
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "Jackknife results\\s+Number of obs\\s*=\\s*74")
  expect_manual_output_match(res, "Replications\\s*=\\s*74")
  expect_manual_output_match(res, "Command: summarize mpg")
  expect_manual_output_match(res, "_jk_1: r\\(mean\\)")
  expect_manual_output_match(res, "_jk_1\\s+21\\.2973\\s+\\.6725511\\s+31\\.67\\s+0\\.000\\s+19\\.9569\\s+22\\.63769")
  expect_manual_output_match(res, "mpg\\s+74\\s+21\\.2973\\s+\\.6725511\\s+19\\.9569\\s+22\\.63769")
})

test_that("jackknife: manual example 2 jackknifed standard deviation with pseudovalues", {
  res <- run_manual_example(
    c(
      "clear",
      "input x",
      "0.1",
      "0.1",
      "0.1",
      "0.4",
      "0.5",
      "1.0",
      "1.1",
      "1.3",
      "1.9",
      "1.9",
      "4.7",
      "end",
      "jackknife sd=r(sd), rclass keep: summarize x",
      "list, sep(4)"
    )
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  # Approx (1e-5): last-digit rounding on jackknife SE/pseudovalues vs Stata.
  expect_manual_row_approx(res, "^\\s*sd\\s+", c(1.343469, 0.624405, 2.15, 0.057, -0.047792, 2.73473), tol = 1e-5)
  expect_manual_row_approx(res, "^\\s*1\\.\\s+\\.1\\s+", c(1.139977), tol = 1e-5)
  expect_manual_output_match(res, "\\.5\\s+\\.824267")
  expect_manual_output_match(res, "4\\.7\\s+7\\.703949")
})

test_that("jackknife: manual examples 3-4 sd and skewness on auto mpg", {
  res <- run_manual_example(
    c(
      'use "auto.dta", clear',
      "jackknife sd=r(sd), rclass keep: summarize mpg",
      "summarize sd, detail",
      "list make mpg sd if sd > 30",
      'use "auto.dta", clear',
      "jackknife sd=r(sd) skew=r(skewness), rclass: summarize mpg, detail"
    )
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  # Approx (1e-5): last-digit rounding on jackknife SE vs Stata.
  expect_manual_row_approx(res, "^\\s*sd\\s+", c(5.785503, 0.6072509, 9.53, 0.000, 4.575254, 6.995753), tol = 1e-5)
  expect_manual_output_match(res, "pseudovalues:\\s*r\\(sd\\)|jackknife|sd")
  expect_manual_output_match(res, "VW Diesel\\s+41\\s+38\\.60905")
  expect_manual_output_match(res, "skew\\s+\\.9487176\\s+\\.3367242\\s+2\\.82\\s+0\\.006\\s+\\.2776272\\s+1\\.619808")
})

test_that("jackknife: manual example 5 regression coefficients", {
  res <- run_manual_example(
    c(
      'use "auto.dta", clear',
      "jackknife: regress mpg weight trunk",
      "regress mpg weight trunk, vce(jackknife, nodots)"
    )
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "weight\\s+-\\s*\\.0056527\\s+\\.0010216\\s+-5\\.53\\s+0\\.000\\s+-\\s*\\.0076887\\s+-\\s*\\.0036167")
  expect_manual_output_match(res, "trunk\\s+-\\s*\\.096229\\s+\\.1486236\\s+-0\\.65\\s+0\\.519\\s+-\\s*\\.3924354\\s+\\.1999773")
  # Approx (1e-5): last-digit rounding on jackknife SE vs Stata.
  expect_manual_row_approx(res, "^\\s*_cons\\s+", c(39.68913, 1.873324, 21.19, 0.000, 35.9556, 43.42266), tol = 1e-5)
})

test_that("jackknife: R oracle reproduces jackknife SEs and pseudovalues", {
  auto <- as.data.frame(manual_auto_df())
  n <- nrow(auto)
  jk <- function(x, f) {
    reps <- vapply(seq_along(x), function(i) f(x[-i]), numeric(1))
    est <- f(x)
    pseudo <- length(x) * est - (length(x) - 1) * reps
    list(est = est,
         se = sqrt((length(x) - 1) / length(x) * sum((reps - mean(reps))^2)),
         pseudo = pseudo)
  }

  expect_equal(n, 74)
  expect_equal(mean(auto$mpg), 21.2973, tolerance = 5e-6)
  expect_equal(sd(auto$mpg) / sqrt(n), 0.6725511, tolerance = 5e-6)

  j_sd <- jk(auto$mpg, sd)
  expect_equal(j_sd$est, 5.785503, tolerance = 5e-6)
  expect_equal(j_sd$se, 0.6072509, tolerance = 5e-6)
  expect_equal(j_sd$pseudo[auto$make == "VW Diesel"], 38.60905, tolerance = 5e-6)

  # Skewness jackknife using Stata's moment formula.
  skew <- function(x) {
    m <- mean(x)
    m2 <- mean((x - m)^2)
    m3 <- mean((x - m)^3)
    m3 / m2^(3 / 2)
  }
  expect_equal(jk(auto$mpg, skew)$se, 0.3367242, tolerance = 5e-6)

  x <- c(0.1, 0.1, 0.1, 0.4, 0.5, 1.0, 1.1, 1.3, 1.9, 1.9, 4.7)
  jx <- jk(x, sd)
  expect_equal(jx$est, 1.343469, tolerance = 5e-6)
  expect_equal(jx$se, 0.624405, tolerance = 5e-6)
  expect_true(all(abs(jx$pseudo[1:3] - 1.139977) < 1e-6))
  expect_true(abs(jx$pseudo[11] - 7.703949) < 1e-6)
})
