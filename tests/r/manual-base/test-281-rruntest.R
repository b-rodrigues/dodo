# Stata 19 Base Reference Manual — runtest
# https://www.stata.com/manuals/rruntest.pdf
#
# Covers every runnable offline example and technical note in the manual:
#   Example 1 (run1.dta, pp. 3-4):
#     use "run1.dta", clear
#     scatter resid year, connect(l) yline(0) title(Regression residuals)
#     runtest resid, thresh(0)
#     generate byte sign = resid>0
#     runtest sign, thresh(0)
#   Technical note 1 (additive.dta, p. 4): two-sample distribution test
#     use "additive.dta", clear
#     list
#     sort miles
#     runtest additive, thresh(1)
#   Technical note 2 (run1.dta, p. 5): runs up-and-down test
#     use "run1.dta", clear
#     generate resid_D = resid - resid[_n-1]
#     runtest resid_D, thresh(0)
#   Technical note 3 & options (pp. 2-3, 5):
#     default median threshold, mean, continuity, in qualifier,
#     leading/trailing missing values allowed, interior missing error, split

expect_runtest_scalars <- function(res, prefix, n, n_below, n_above, n_runs, mean_r, var_r, z, p, tol = 1e-8) {
  expect_equal(manual_num(res, paste0(prefix, "_N")), n, tolerance = 0)
  expect_equal(manual_num(res, paste0(prefix, "_NB")), n_below, tolerance = 0)
  expect_equal(manual_num(res, paste0(prefix, "_NA")), n_above, tolerance = 0)
  expect_equal(manual_num(res, paste0(prefix, "_NR")), n_runs, tolerance = 0)
  expect_equal(manual_num(res, paste0(prefix, "_MEAN")), mean_r, tolerance = tol)
  expect_equal(manual_num(res, paste0(prefix, "_VAR")), var_r, tolerance = tol)
  expect_equal(manual_num(res, paste0(prefix, "_Z")), z, tolerance = tol)
  expect_equal(manual_num(res, paste0(prefix, "_P")), p, tolerance = tol)
}

test_that("runtest: example 1 plot, resid, and binary sign (run1.dta, pp. 3-4)", {
  res <- run_manual_example(
    c(
      'use "run1.dta", clear',
      "scatter resid year, connect(l) yline(0) title(Regression residuals) saving(resid.gph, replace)",
      "graph export resid.svg, replace",
      "runtest resid, thresh(0)",
      'display "R1_N=" r(N)',
      'display "R1_NB=" r(N_below)',
      'display "R1_NA=" r(N_above)',
      'display "R1_NR=" r(n_runs)',
      'display "R1_MEAN=" r(mean)',
      'display "R1_VAR=" r(Var)',
      'display "R1_Z=" r(z)',
      'display "R1_P=" r(p)',
      "generate byte sign = resid>0",
      "runtest sign, thresh(0)",
      'display "R2_N=" r(N)',
      'display "R2_NB=" r(N_below)',
      'display "R2_NA=" r(N_above)',
      'display "R2_NR=" r(n_runs)',
      'display "R2_MEAN=" r(mean)',
      'display "R2_VAR=" r(Var)',
      'display "R2_Z=" r(z)',
      'display "R2_P=" r(p)'
    ),
    data = c("run1")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)

  # Printed output for resid (p. 3)
  expect_manual_output_match(res, "N\\(resid <= 0\\) = 8")
  expect_manual_output_match(res, "N\\(resid > 0\\) = 8")
  expect_manual_output_match(res, "\\bobs = 16")
  expect_manual_output_match(res, "N\\(runs\\) = 5")
  expect_manual_output_match(res, "\\bz = -2\\.07")
  expect_manual_output_match(res, "Prob>\\|z\\| = \\.04")

  # Printed output for sign (p. 4)
  expect_manual_output_match(res, "N\\(sign <= 0\\) = 8")
  expect_manual_output_match(res, "N\\(sign > 0\\) = 8")

  # All 8 stored r() scalars (p. 6) — exact formula oracle
  exp_var <- 2 * 8 * 8 * (2 * 8 * 8 - 16) / (16^2 * 15)
  exp_z <- (5 - 9) / sqrt(exp_var)
  exp_p <- 2 * pnorm(-abs(exp_z))
  expect_runtest_scalars(res, "R1", 16, 8, 8, 5, 9, exp_var, exp_z, exp_p)
  expect_runtest_scalars(res, "R2", 16, 8, 8, 5, 9, exp_var, exp_z, exp_p)

  # SVG structure (p. 3): scatter resid year, connect(l) yline(0) title(Regression residuals)
  expect_manual_plot_saved(res, "resid.svg")
  svg_path <- file.path(res$workdir, "resid.svg")
  if (file.exists(svg_path)) {
    svg <- paste(readLines(svg_path, warn = FALSE), collapse = "\n")
    expect_true(grepl("<svg\\b", svg, perl = TRUE))
    expect_true(grepl("Regression residuals", svg, fixed = TRUE))
    expect_true(grepl('data-yline="0"', svg, fixed = TRUE))
    expect_equal(length(gregexpr("<circle\\b", svg, perl = TRUE)[[1]]), 16L)
    expect_true(grepl(">Year<", svg, fixed = TRUE), info = "Missing variable label 'Year' on x-axis")
    expect_true(grepl(">Residual<", svg, fixed = TRUE), info = "Missing variable label 'Residual' on y-axis")
    expect_true(
      grepl("<(path|polyline)\\b", svg, perl = TRUE),
      info = "connect(l) should emit a connecting <path> or <polyline> in resid.svg"
    )
  }
})

test_that("runtest: technical note 1 two-sample test (additive.dta, p. 4)", {
  res <- run_manual_example(
    c(
      'use "additive.dta", clear',
      "list",
      "sort miles",
      "runtest additive, thresh(1)",
      'display "R_N=" r(N)',
      'display "R_NB=" r(N_below)',
      'display "R_NA=" r(N_above)',
      'display "R_NR=" r(n_runs)',
      'display "R_MEAN=" r(mean)',
      'display "R_VAR=" r(Var)',
      'display "R_Z=" r(z)',
      'display "R_P=" r(p)'
    ),
    data = c("additive")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)

  # list rows (p. 4)
  expect_manual_output_match(res, "1\\.\\s+1\\s+4024")
  expect_manual_output_match(res, "3\\.\\s+1\\s+7993")
  expect_manual_output_match(res, "8\\.\\s+2\\s+1051")
  expect_manual_output_match(res, "10\\.\\s+2\\s+4232")

  # Printed output (p. 4)
  expect_manual_output_match(res, "N\\(additive <= 1\\) = 5")
  expect_manual_output_match(res, "N\\(additive > 1\\) = 5")
  expect_manual_output_match(res, "\\bobs = 10")
  expect_manual_output_match(res, "N\\(runs\\) = 4")
  expect_manual_output_match(res, "\\bz = -1\\.34")
  expect_manual_output_match(res, "Prob>\\|z\\| = \\.18")

  # Exact stored r() scalars
  exp_var <- 2 * 5 * 5 * (2 * 5 * 5 - 10) / (10^2 * 9)
  exp_z <- (4 - 6) / sqrt(exp_var)
  exp_p <- 2 * pnorm(-abs(exp_z))
  expect_runtest_scalars(res, "R", 10, 5, 5, 4, 6, exp_var, exp_z, exp_p)
})

test_that("runtest: technical note 2 runs up-and-down test (run1.dta, p. 5)", {
  res <- run_manual_example(
    c(
      'use "run1.dta", clear',
      "generate resid_D = resid - resid[_n-1]",
      "runtest resid_D, thresh(0)",
      'display "R_N=" r(N)',
      'display "R_NB=" r(N_below)',
      'display "R_NA=" r(N_above)',
      'display "R_NR=" r(n_runs)',
      'display "R_MEAN=" r(mean)',
      'display "R_VAR=" r(Var)',
      'display "R_Z=" r(z)',
      'display "R_P=" r(p)'
    ),
    data = c("run1")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "\\(1 missing value generated\\)")
  expect_manual_output_match(res, "N\\(resid_D <= 0\\) = 7")
  expect_manual_output_match(res, "N\\(resid_D > 0\\) = 8")
  expect_manual_output_match(res, "\\bobs = 15")
  expect_manual_output_match(res, "N\\(runs\\) = 6")
  expect_manual_output_match(res, "\\bz = -1\\.33")
  expect_manual_output_match(res, "Prob>\\|z\\| = \\.18")

  exp_mean <- 2 * 7 * 8 / 15 + 1
  exp_var <- 2 * 7 * 8 * (2 * 7 * 8 - 15) / (15^2 * 14)
  exp_z <- (6 - exp_mean) / sqrt(exp_var)
  exp_p <- 2 * pnorm(-abs(exp_z))
  expect_runtest_scalars(res, "R", 15, 7, 8, 6, exp_mean, exp_var, exp_z, exp_p)
})

test_that("runtest: options, in qualifier, and missing-value rules (pp. 2-3, 5)", {
  res <- run_manual_example(
    c(
      'use "run1.dta", clear',
      "runtest resid",
      'display "MED_N=" r(N)',
      'display "MED_NR=" r(n_runs)',
      "runtest resid, mean",
      'display "MEAN_N=" r(N)',
      'display "MEAN_NR=" r(n_runs)',
      "runtest resid, thresh(0) continuity",
      'display "CC_N=" r(N)',
      'display "CC_NB=" r(N_below)',
      'display "CC_NA=" r(N_above)',
      'display "CC_NR=" r(n_runs)',
      'display "CC_MEAN=" r(mean)',
      'display "CC_VAR=" r(Var)',
      'display "CC_Z=" r(z)',
      'display "CC_P=" r(p)',
      "runtest resid in 2/15, thresh(0)",
      'display "IN_N=" r(N)',
      'display "IN_NB=" r(N_below)',
      'display "IN_NA=" r(N_above)',
      'display "IN_NR=" r(n_runs)',
      'display "IN_MEAN=" r(mean)',
      'display "IN_VAR=" r(Var)',
      'display "IN_Z=" r(z)',
      'display "IN_P=" r(p)',
      "replace resid = . in 1",
      "runtest resid, thresh(0)",
      'display "LEAD_N=" r(N)',
      'display "LEAD_NR=" r(n_runs)',
      'use "run1.dta", clear',
      "replace resid = . in 16",
      "runtest resid, thresh(0)",
      'display "TRAIL_N=" r(N)',
      'display "TRAIL_NR=" r(n_runs)',
      'use "run1.dta", clear',
      "replace resid = . in 5",
      "capture runtest resid, thresh(0)",
      'display "INT_RC=" _rc',
      'use "run1.dta", clear',
      "generate byte sign = resid>0",
      "set seed 12345",
      "runtest sign, thresh(0) split",
      'display "SPLIT_N=" r(N)'
    ),
    data = c("run1")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)

  # default median & mean thresholds
  expect_manual_output_match(res, "N\\(resid <= \\.12\\) = 8")
  expect_manual_output_match(res, "N\\(resid <= -\\.00375\\) = 8")
  expect_equal(manual_num(res, "MED_N"), 16)
  expect_equal(manual_num(res, "MED_NR"), 5)
  expect_equal(manual_num(res, "MEAN_N"), 16)
  expect_equal(manual_num(res, "MEAN_NR"), 5)

  # continuity correction
  cc_var <- 2 * 8 * 8 * (2 * 8 * 8 - 16) / (16^2 * 15)
  cc_z <- (5 - 9 + 0.5) / sqrt(cc_var)
  cc_p <- 2 * pnorm(-abs(cc_z))
  expect_manual_output_match(res, "\\bz = -1\\.81")
  expect_manual_output_match(res, "Prob>\\|z\\| = \\.07")
  expect_runtest_scalars(res, "CC", 16, 8, 8, 5, 9, cc_var, cc_z, cc_p)

  # in 2/15 qualifier
  in_mean <- 2 * 8 * 6 / 14 + 1
  in_var <- 2 * 8 * 6 * (2 * 8 * 6 - 14) / (14^2 * 13)
  in_z <- (5 - in_mean) / sqrt(in_var)
  in_p <- 2 * pnorm(-abs(in_z))
  expect_runtest_scalars(res, "IN", 14, 8, 6, 5, in_mean, in_var, in_z, in_p)

  # leading/trailing missings tolerated; interior missing errors
  expect_equal(manual_num(res, "LEAD_N"), 15)
  expect_equal(manual_num(res, "LEAD_NR"), 5)
  expect_equal(manual_num(res, "TRAIL_N"), 15)
  expect_equal(manual_num(res, "TRAIL_NR"), 5)
  expect_gt(manual_num(res, "INT_RC"), 0)

  # split handles ties without error
  expect_equal(manual_num(res, "SPLIT_N"), 16)
})
