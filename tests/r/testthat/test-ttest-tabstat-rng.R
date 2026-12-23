test_that("ttest one-sample and two-sample (equal & unequal) match R t.test() exactly", {
  df <- data.frame(
    y = c(10, 12, 14, 16, 18, 22, 25, 29, 31, NA_real_),
    grp = c(0, 0, 0, 0, 0, 1, 1, 1, 1, 1)
  )

  # One-sample ttest y == 15
  t1 <- t.test(df$y, mu = 15)
  # Two-sample equal variance
  t2_eq <- t.test(y ~ grp, data = df, var.equal = TRUE)
  # Two-sample Welch (unequal)
  t2_uneq <- t.test(y ~ grp, data = df, var.equal = FALSE)

  res <- run_do_string(
    c(
      'qui use "input.dta", clear',
      "qui ttest y == 15",
      "assert r(N_1) == 9",
      sprintf("assert abs(r(mu_1) - %.15f) < 1e-12", unname(t1$estimate)),
      sprintf("assert abs(r(t) - %.15f) < 1e-12", unname(t1$statistic)),
      sprintf("assert abs(r(df_t) - %.15f) < 1e-12", unname(t1$parameter)),
      "qui ttest y, by(grp)",
      "assert r(N_1) == 5",
      "assert r(N_2) == 4",
      sprintf("assert abs(r(t) - %.15f) < 1e-12", unname(t2_eq$statistic)),
      sprintf("assert abs(r(df_t) - %.15f) < 1e-12", unname(t2_eq$parameter)),
      "qui ttest y, by(grp) unequal",
      sprintf("assert abs(r(t) - %.15f) < 1e-12", unname(t2_uneq$statistic)),
      sprintf("assert abs(r(df_t) - %.15f) < 1e-10", unname(t2_uneq$parameter))
    ),
    input_df = df
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)
  expect_identical(res$status, 0L, info = res$output)
})

test_that("tabstat prints requested statistics overall and by group", {
  df <- data.frame(grp = c(1, 1, 2, 2), x = c(10, 20, 30, 50))

  res <- run_do_string(
    c(
      'qui use "input.dta", clear',
      "tabstat x, statistics(n mean sd min max) by(grp)"
    ),
    input_df = df,
    quiet = FALSE
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)
  expect_identical(res$status, 0L, info = res$output)
  expect_match(res$output, "15\\.0000")
  expect_match(res$output, "40\\.0000")
})

test_that("set seed makes runiform() and rnormal() deterministic and reproducible", {
  res <- run_do_string(
    c(
      "clear",
      "set obs 20",
      "set seed 42",
      "gen double u1 = runiform()",
      "gen double n1 = rnormal(10, 2)",
      "set seed 42",
      "gen double u2 = runiform()",
      "gen double n2 = rnormal(10, 2)",
      "assert u1 == u2",
      "assert n1 == n2",
      "assert u1 > 0 & u1 < 1"
    )
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)
  expect_identical(res$status, 0L, info = res$output)
})
