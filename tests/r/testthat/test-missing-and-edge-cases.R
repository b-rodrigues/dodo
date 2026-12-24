test_that("extended missing values (., .a, .b, .z) preserve exact tags and Stata sort order", {
  df <- data.frame(
    x = c(haven::tagged_na("z"), 10, NA_real_, -5, haven::tagged_na("a"), 0, haven::tagged_na("b"))
  )

  res <- run_do_string(
    c(
      'qui use "input.dta", clear',
      "sort x",
      'qui save "sorted_asc.dta", replace',
      "gsort -x",
      'qui save "sorted_desc.dta", replace',
      "gsort -x, mfirst",
      'qui save "sorted_desc_mfirst.dta", replace'
    ),
    input_df = df
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)
  expect_identical(res$status, 0L, info = res$output)

  expected_asc <- data.frame(
    x = c(-5, 0, 10, NA_real_, haven::tagged_na("a"), haven::tagged_na("b"), haven::tagged_na("z"))
  )
  # [D] gsort: descending sort places missing values LAST unless `mfirst` is specified.
  expected_desc <- data.frame(
    x = c(10, 0, -5, NA_real_, haven::tagged_na("a"), haven::tagged_na("b"), haven::tagged_na("z"))
  )
  expected_desc_mfirst <- data.frame(
    x = rev(expected_asc$x)
  )
  expect_dta_matches_df(file.path(res$workdir, "sorted_asc.dta"), expected_asc)
  expect_dta_matches_df(file.path(res$workdir, "sorted_desc.dta"), expected_desc)
  expect_dta_matches_df(file.path(res$workdir, "sorted_desc_mfirst.dta"), expected_desc_mfirst)
})

test_that("empty datasets (N == 0) and zero-matching if qualifiers behave cleanly across commands", {
  df <- data.frame(x = c(1, 2, 3), y = c(4, 5, 6))

  res <- run_do_string(
    c(
      'qui use "input.dta", clear',
      "qui summarize x if x > 100",
      "assert r(N) == 0",
      "assert r(sum_w) == 0",
      "assert missing(r(mean))",
      "qui count if x > 100",
      "assert r(N) == 0",
      "qui tabulate x if x > 100",
      "assert r(N) == 0",
      "assert r(r) == 0",
      "drop if x > 0",
      "qui describe",
      "assert r(N) == 0",
      "assert r(k) == 2",
      "gen double z = x + y",
      "qui describe",
      "assert r(N) == 0",
      "assert r(k) == 3",
      "qui count",
      "assert r(N) == 0",
      "qui summarize z",
      "assert r(N) == 0",
      "assert missing(r(mean))",
      "qui correlate x y",
      "assert r(N) == 0",
      "assert missing(r(rho))",
      "qui duplicates report",
      "assert r(N) == 0",
      "assert r(unique_value) == 0",
      'qui save "empty.dta", replace'
    ),
    input_df = df
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)
  expect_identical(res$status, 0L, info = res$output)

  out <- haven::read_dta(file.path(res$workdir, "empty.dta"))
  expect_identical(nrow(out), 0L)
  expect_identical(names(out), c("x", "y", "z"))
})

test_that("cross-command statistical identities hold consistently with missing values", {
  df <- data.frame(
    x = c(1, 2, 3, 4, 5, 6, 7, NA_real_, haven::tagged_na("a")),
    y = c(2.5, 4.1, 6.2, 7.8, 10.5, 11.9, 14.3, 99, 88)
  )

  res <- run_do_string(
    c(
      'qui use "input.dta", clear',
      # 1. count(!missing) == summarize r(N)
      "qui count if !missing(x)",
      "scalar n_cnt = r(N)",
      "qui summarize x, detail",
      "assert r(N) == n_cnt",
      "scalar s_mean = r(mean)",
      "scalar s_p50 = r(p50)",
      # 2. egen mean/median match summarize
      "egen double em = mean(x)",
      "egen double emed = median(x)",
      "assert abs(em - s_mean) < 1e-12",
      "assert abs(emed - s_p50) < 1e-12",
      # 3. ttest mean matches summarize
      "qui ttest x == 0",
      "assert abs(r(mu_1) - s_mean) < 1e-12",
      # 4. simple OLS R^2 == correlate rho^2, and residuals average 0 over e(sample)
      "qui correlate y x",
      "scalar rho2 = r(rho)^2",
      "qui regress y x",
      "assert abs(e(r2) - rho2) < 1e-12",
      "qui count if e(sample)",
      "assert r(N) == e(N)",
      "predict double uhat, residuals",
      "qui summarize uhat",
      "assert r(N) == e(N)",
      "assert abs(r(mean)) < 1e-12",
      # 5. collapse matches summarize mean, median, and count
      "collapse (mean) cm = x (median) cmed = x (count) cn = x",
      "assert cn == n_cnt",
      "assert abs(cm - s_mean) < 1e-12",
      "assert abs(cmed - s_p50) < 1e-12"
    ),
    input_df = df
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)
  expect_identical(res$status, 0L, info = res$output)
})
