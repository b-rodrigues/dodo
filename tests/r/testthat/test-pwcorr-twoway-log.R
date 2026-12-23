test_that("pwcorr uses pairwise deletion (unlike correlate's listwise deletion) and stores r()", {
  # Pair (x, y) has 4 complete obs; z is missing on row 1, so listwise N = 3, pairwise N(x,y) = 4
  df <- data.frame(
    x = c(1, 2, 3, 4),
    y = c(2, 4, 5, 8),
    z = c(NA_real_, 10, 20, 30)
  )
  rho_pw <- cor(df$x, df$y, use = "pairwise.complete.obs")
  rho_lw <- cor(df$x[2:4], df$y[2:4])

  res <- run_do_string(
    c(
      'qui use "input.dta", clear',
      "qui correlate x y z",
      "assert r(N) == 3",
      sprintf("assert abs(r(rho) - %.15f) < 1e-12", rho_lw),
      "qui pwcorr x y z",
      "assert r(N) == 4",
      sprintf("assert abs(r(rho) - %.15f) < 1e-12", rho_pw)
    ),
    input_df = df
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)
  expect_identical(res$status, 0L, info = res$output)
})

test_that("two-way tabulate stores r(N), r(r), r(c), and exact Pearson r(chi2)", {
  df <- data.frame(
    a = c(0, 0, 0, 0, 1, 1, 1, 1, NA_real_),
    b = c(0, 0, 1, 1, 0, 1, 1, 1, 0)
  )
  tbl <- table(df$a, df$b)
  expected_chi2 <- unname(suppressWarnings(chisq.test(tbl, correct = FALSE))$statistic)

  res <- run_do_string(
    c(
      'qui use "input.dta", clear',
      "qui tabulate a b, chi2",
      "assert r(N) == 8",
      "assert r(r) == 2",
      "assert r(c) == 2",
      sprintf("assert abs(r(chi2) - %.15f) < 1e-12", expected_chi2),
      "qui tabulate a b, missing",
      "assert r(N) == 9",
      "assert r(r) == 3",
      "assert r(c) == 2"
    ),
    input_df = df
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)
  expect_identical(res$status, 0L, info = res$output)
})

test_that("log using and log close create real log files and respect name() and replace", {
  res <- run_do_string(
    c(
      "capture log close mylog",
      "assert _rc != 0",
      'log using "session.log", replace text name(mylog)',
      'display "logged line"',
      "log close mylog",
      'capture confirm file "session.log"',
      "assert _rc == 0"
    ),
    quiet = FALSE
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)
  expect_identical(res$status, 0L, info = res$output)
  expect_true(file.exists(file.path(res$workdir, "session.log")))
})
