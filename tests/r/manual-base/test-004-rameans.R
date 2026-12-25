# Stata 19 Base Reference Manual — ameans
# https://www.stata.com/manuals/rameans.pdf
#
# Example 1: x has 8 observations: 5, 4, -4, -5, 0, 0, missing, 7.
# The manual runs:
#   . ameans x
#   . ameans x, add(5)
#
# Manual printed results for `ameans x`:
#   Arithmetic: Obs 7, Mean 1, CI [-3.204405, 5.204405]
#   Geometric:  Obs 3, Mean 5.192494, CI [2.57899, 10.45448]
#   Harmonic:   Obs 3, Mean 5.060241, CI [3.023008, 15.5179]
# Manual printed results for `ameans x, add(5)`:
#   Arithmetic: Obs 7, Mean 6, CI [1.795595, 10.2044]
#   Geometric:  Obs 6, Mean 5.477226, CI [2.1096, 14.22071]
#   Harmonic:   Obs 6, Mean 3.540984, CI missing (marked with *) because the
#               confidence interval for the harmonic mean is undefined.

manual_ameans_data <- function() {
  data.frame(x = c(5, 4, -4, -5, 0, 0, NA_real_, 7))
}

manual_ameans_script <- function() {
  c(
    'use "input.dta", clear',
    "ameans x",
    'display "A_N=" r(N)',
    'display "A_NPOS=" r(N_pos)',
    'display "A_MEAN=" r(mean)',
    'display "A_LB=" r(lb)',
    'display "A_UB=" r(ub)',
    'display "A_VAR=" r(Var)',
    'display "A_MEAN_G=" r(mean_g)',
    'display "A_LB_G=" r(lb_g)',
    'display "A_UB_G=" r(ub_g)',
    'display "A_VAR_G=" r(Var_g)',
    'display "A_MEAN_H=" r(mean_h)',
    'display "A_LB_H=" r(lb_h)',
    'display "A_UB_H=" r(ub_h)',
    'display "A_VAR_H=" r(Var_h)',
    'display "A_LEVEL=" r(level)',
    "ameans x, add(5)",
    'display "B_N=" r(N)',
    'display "B_NPOS=" r(N_pos)',
    'display "B_MEAN=" r(mean)',
    'display "B_LB=" r(lb)',
    'display "B_UB=" r(ub)',
    'display "B_MEAN_G=" r(mean_g)',
    'display "B_LB_G=" r(lb_g)',
    'display "B_UB_G=" r(ub_g)',
    'display "B_MEAN_H=" r(mean_h)',
    'display "B_LB_H=" r(lb_h)',
    'display "B_UB_H=" r(ub_h)'
  )
}

test_that("ameans: manual example 1 prints arithmetic, geometric, and harmonic means", {
  res <- run_do_string(manual_ameans_script(), input_df = manual_ameans_data(), quiet = FALSE)
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)

  # Printed table rows from Example 1, `ameans x`.
  expect_manual_output_match(res, "x\\s+Arithmetic\\s+7\\s+1\\s+-3\\.204405\\s+5\\.204405")
  expect_manual_output_match(res, "Geometric\\s+3\\s+5\\.192494\\s+2\\.57899\\s+10\\.45448")
  expect_manual_output_match(res, "Harmonic\\s+3\\s+5\\.060241\\s+3\\.023008\\s+15\\.5179")

  # Printed table rows from Example 1, `ameans x, add(5)`.
  expect_manual_output_match(res, "x\\s+Arithmetic\\s+7\\s+6\\s+1\\.795595\\s+10\\.2044\\*?")
  expect_manual_output_match(res, "Geometric\\s+6\\s+5\\.477226\\s+2\\.1096\\s+14\\.22071\\*?")
  expect_manual_output_match(res, "Harmonic\\s+6\\s+3\\.540984\\s+\\.\\s+\\.\\*?")

  # Stored results for `ameans x` (manual "Stored results" contract).
  expect_equal(manual_num(res, "A_N"), 7)
  expect_equal(manual_num(res, "A_NPOS"), 3)
  expect_equal(manual_num(res, "A_MEAN"), 1, tolerance = 1e-6)
  expect_equal(manual_num(res, "A_LB"), -3.204405, tolerance = 1e-6)
  expect_equal(manual_num(res, "A_UB"), 5.204405, tolerance = 1e-6)
  expect_equal(manual_num(res, "A_VAR"), 20.6666667, tolerance = 1e-6)
  expect_equal(manual_num(res, "A_MEAN_G"), 5.192494, tolerance = 1e-6)
  expect_equal(manual_num(res, "A_LB_G"), 2.57899, tolerance = 1e-5)
  expect_equal(manual_num(res, "A_UB_G"), 10.45448, tolerance = 1e-5)
  expect_equal(manual_num(res, "A_VAR_G"), 0.07936274, tolerance = 1e-8)
  expect_equal(manual_num(res, "A_MEAN_H"), 5.060241, tolerance = 1e-6)
  expect_equal(manual_num(res, "A_LB_H"), 3.023008, tolerance = 1e-6)
  expect_equal(manual_num(res, "A_UB_H"), 15.5179, tolerance = 1e-4)
  expect_equal(manual_num(res, "A_VAR_H"), 0.00287415, tolerance = 1e-8)
  expect_equal(manual_num(res, "A_LEVEL"), 95)

  # Stored results for `ameans x, add(5)`.
  expect_equal(manual_num(res, "B_N"), 7)
  expect_equal(manual_num(res, "B_NPOS"), 6)
  expect_equal(manual_num(res, "B_MEAN"), 6, tolerance = 1e-6)
  expect_equal(manual_num(res, "B_LB"), 1.795595, tolerance = 1e-6)
  expect_equal(manual_num(res, "B_UB"), 10.2044, tolerance = 1e-4)
  expect_equal(manual_num(res, "B_MEAN_G"), 5.477226, tolerance = 1e-6)
  expect_equal(manual_num(res, "B_LB_G"), 2.1096, tolerance = 1e-4)
  expect_equal(manual_num(res, "B_UB_G"), 14.22071, tolerance = 1e-5)
  expect_equal(manual_num(res, "B_MEAN_H"), 3.540984, tolerance = 1e-6)
  expect_true(is.na(manual_num(res, "B_LB_H")))
  expect_true(is.na(manual_num(res, "B_UB_H")))
})

test_that("ameans: R oracle independently reproduces manual example 1 results", {
  x <- manual_ameans_data()$x
  tcrit <- function(n) qt(0.975, df = n - 1)

  ci_stats <- function(v) {
    v <- v[!is.na(v)]
    n <- length(v)
    m <- mean(v)
    s <- sd(v)
    se <- s / sqrt(n)
    list(n = n, mean = m, lb = m - tcrit(n) * se, ub = m + tcrit(n) * se, var = var(v))
  }

  # Arithmetic mean on untransformed data.
  a <- ci_stats(x)
  expect_equal(a$n, 7)
  expect_equal(a$mean, 1)
  expect_equal(a$lb, -3.204405, tolerance = 1e-6)
  expect_equal(a$ub, 5.204405, tolerance = 1e-6)
  expect_equal(a$var, 20.6666667, tolerance = 1e-6)

  # Geometric mean = exp(mean(log(positive x))).
  pos <- x[!is.na(x) & x > 0]
  gl <- ci_stats(log(pos))
  expect_equal(length(pos), 3)
  expect_equal(exp(gl$mean), 5.192494, tolerance = 1e-6)
  expect_equal(exp(gl$lb), 2.57899, tolerance = 1e-5)
  expect_equal(exp(gl$ub), 10.45448, tolerance = 1e-5)
  expect_equal(gl$var, 0.07936274, tolerance = 1e-8)

  # Harmonic mean = 1 / mean(1/positive x); CI = [1/U, 1/L] when L > 0.
  hl <- ci_stats(1 / pos)
  expect_equal(1 / hl$mean, 5.060241, tolerance = 1e-6)
  expect_equal(1 / hl$ub, 3.023008, tolerance = 1e-6)
  expect_equal(1 / hl$lb, 15.5179, tolerance = 1e-4)
  expect_equal(hl$var, 0.00287415, tolerance = 1e-8)

  # add(5) shifts each value by 5 before computing all three means.
  y <- x + 5
  a5 <- ci_stats(y)
  expect_equal(a5$n, 7)
  expect_equal(a5$mean, 6)
  expect_equal(a5$lb, 1.795595, tolerance = 1e-6)
  expect_equal(a5$ub, 10.2044, tolerance = 1e-4)

  pos5 <- y[!is.na(y) & y > 0]
  g5 <- ci_stats(log(pos5))
  expect_equal(length(pos5), 6)
  expect_equal(exp(g5$mean), 5.477226, tolerance = 1e-6)
  expect_equal(exp(g5$lb), 2.1096, tolerance = 1e-4)
  expect_equal(exp(g5$ub), 14.22071, tolerance = 1e-5)

  h5 <- ci_stats(1 / pos5)
  expect_equal(1 / h5$mean, 3.540984, tolerance = 1e-6)
  expect_true(h5$lb <= 0) # CI for harmonic mean is undefined, matching the manual.
})
