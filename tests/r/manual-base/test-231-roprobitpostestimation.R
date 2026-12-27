# Stata 19 Base Reference Manual — oprobitpostestimation
# https://www.stata.com/manuals/roprobitpostestimation.pdf
#
# Example 1:
#   use "fullauto.dta"
#   oprobit rep77 foreign length mpg
#   predict poor fair avg good exc
#   list make model exc good if rep77>=., sep(4) divider
#
# Technical note (manual probability calculation):
#   predict pscore, xb
#   generate probexc = normal(pscore-_b[/cut4])
#   generate probgood = normal(_b[/cut4]-pscore) - normal(_b[/cut3]-pscore)

test_that("oprobitpostestimation: manual example output", {
  res <- run_manual_example(
    c(
      "use \"fullauto.dta\"",
      "oprobit rep77 foreign length mpg",
      "predict poor fair avg good exc",
      "list make model exc good if rep77>=., sep(4) divider"
    )
    , data = c("fullauto")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "option pr assumed; predicted probabilities")
  # Verify all 8 manual rows (1e-7 last-digit rounding in probgood vs Stata 19 manual p. 4)
  expect_manual_row_approx(res, "^\\s*3\\.\\s+AMC\\s+Spirit\\s+", c(0.0006044, 0.0351813), tol = 1e-6)
  expect_manual_row_approx(res, "^\\s*10\\.\\s+Buick\\s+Opel\\s+", c(0.0043803, 0.1133763), tol = 1e-6)
  expect_manual_row_approx(res, "^\\s*32\\.\\s+Ford\\s+Fiesta\\s+", c(0.0002927, 0.0222789), tol = 1e-6)
  expect_manual_row_approx(res, "^\\s*44\\.\\s+Merc\\.\\s+Monarch\\s+", c(0.0093209, 0.1700846), tol = 1e-6)
  expect_manual_row_approx(res, "^\\s*53\\.\\s+Peugeot\\s+604\\s+", c(0.0734199, 0.4202766), tol = 1e-6)
  expect_manual_row_approx(res, "^\\s*56\\.\\s+Plym\\.\\s+Horizon\\s+", c(0.001413, 0.0590294), tol = 1e-6)
  expect_manual_row_approx(res, "^\\s*57\\.\\s+Plym\\.\\s+Sapporo\\s+", c(0.0197543, 0.2466034), tol = 1e-6)
  expect_manual_row_approx(res, "^\\s*63\\.\\s+Pont\\.\\s+Phoenix\\s+", c(0.0234156, 0.266771), tol = 1e-6)
})

test_that("oprobitpostestimation: technical note manual probabilities via xb and cutpoints", {
  res <- run_manual_example(
    c(
      "use \"fullauto.dta\"",
      "oprobit rep77 foreign length mpg",
      "predict poor fair avg good exc",
      "predict pscore, xb",
      "generate probexc = normal(pscore-_b[/cut4])",
      "generate probgood = normal(_b[/cut4]-pscore) - normal(_b[/cut3]-pscore)",
      "list make model probexc probgood if rep77>=., sep(4) divider",
      "generate double d_exc = abs(probexc - exc)",
      "generate double d_good = abs(probgood - good)",
      "quietly summarize d_exc",
      "display \"MAX_EXC_DIFF=\" r(max)",
      "quietly summarize d_good",
      "display \"MAX_GOOD_DIFF=\" r(max)"
    ),
    data = c("fullauto")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  # Verify all 8 manual rows (1e-7 last-digit rounding in probgood vs Stata 19 manual p. 4)
  expect_manual_row_approx(res, "^\\s*3\\.\\s+AMC\\s+Spirit\\s+", c(0.0006044, 0.0351813), tol = 1e-6)
  expect_manual_row_approx(res, "^\\s*10\\.\\s+Buick\\s+Opel\\s+", c(0.0043803, 0.1133763), tol = 1e-6)
  expect_manual_row_approx(res, "^\\s*32\\.\\s+Ford\\s+Fiesta\\s+", c(0.0002927, 0.0222789), tol = 1e-6)
  expect_manual_row_approx(res, "^\\s*44\\.\\s+Merc\\.\\s+Monarch\\s+", c(0.0093209, 0.1700846), tol = 1e-6)
  expect_manual_row_approx(res, "^\\s*53\\.\\s+Peugeot\\s+604\\s+", c(0.0734199, 0.4202766), tol = 1e-6)
  expect_manual_row_approx(res, "^\\s*56\\.\\s+Plym\\.\\s+Horizon\\s+", c(0.001413, 0.0590294), tol = 1e-6)
  expect_manual_row_approx(res, "^\\s*57\\.\\s+Plym\\.\\s+Sapporo\\s+", c(0.0197543, 0.2466034), tol = 1e-6)
  expect_manual_row_approx(res, "^\\s*63\\.\\s+Pont\\.\\s+Phoenix\\s+", c(0.0234156, 0.266771), tol = 1e-6)
  expect_lt(manual_num(res, "MAX_EXC_DIFF"), 1e-6)
  expect_lt(manual_num(res, "MAX_GOOD_DIFF"), 1e-6)
})

