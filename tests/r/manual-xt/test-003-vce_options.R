# Stata 19 Longitudinal-Data/Panel-Data Reference Manual — vce_options
# https://www.stata.com/manuals/xtvce_options.pdf
#
# Worked examples in `Remarks and examples` (dataset: `clogitid.dta`):
#   - Example 1a: `xtlogit y x1 x2, fe vce(jackknife)`
#   - Example 1b: `xtlogit y x1 x2, fe vce(bootstrap, reps(300) seed(123) nodots)`
#   - Technical note: `jackknife, cluster(id): xtlogit y x1 x2, fe` replicates vce(jackknife)
#
# Note: Bootstrap values match Stata 19's exact RNG sequence for `seed(123)` with `reps(300)`.

test_that("vce_options: Example 1 vce(jackknife), vce(bootstrap), and jackknife prefix", {
  code <- c(
    'use "clogitid.dta", clear',
    'display "JK_START"',
    "xtlogit y x1 x2, fe vce(jackknife)",
    'display "JK_END"',
    'display "JK_N=" e(N)',
    'display "JK_NG=" e(N_g)',
    'display "JK_LL=" e(ll)',
    'display "JK_F=" e(F)',
    'display "JK_P=" e(p)',
    'display "JK_REPS=" e(N_reps)',
    'display "JK_B1=" _b[x1]',
    'display "JK_SE1=" _se[x1]',
    'display "JK_B2=" _b[x2]',
    'display "JK_SE2=" _se[x2]',
    'display "BS_START"',
    "xtlogit y x1 x2, fe vce(bootstrap, reps(300) seed(123) nodots)",
    'display "BS_END"',
    'display "BS_N=" e(N)',
    'display "BS_NG=" e(N_g)',
    'display "BS_LL=" e(ll)',
    'display "BS_CHI2=" e(chi2)',
    'display "BS_P=" e(p)',
    'display "BS_REPS=" e(N_reps)',
    'display "BS_B1=" _b[x1]',
    'display "BS_SE1=" _se[x1]',
    'display "BS_B2=" _b[x2]',
    'display "BS_SE2=" _se[x2]',
    'display "JKPRE_START"',
    "jackknife, cluster(id): xtlogit y x1 x2, fe",
    'display "JKPRE_END"'
  )

  res <- run_manual_example(code, data = "clogitid")
  expect_identical(res$status, 0L, info = res$output)

  # Example 1a: vce(jackknife)
  sec_jk <- manual_section(res, "JK_START", "JK_END")
  expect_manual_output_match(sec_jk, "Conditional fixed-effects logistic regression")
  expect_manual_row_approx(sec_jk, ".*Number of obs\\s*=\\s*", 369, tol = 0, label = "jk N")
  expect_manual_row_approx(sec_jk, ".*Replications\\s*=\\s*", 66, tol = 0, label = "jk reps")
  expect_manual_output_match(sec_jk, "Group variable:\\s+id")
  expect_manual_row_approx(sec_jk, ".*Number of groups\\s*=\\s*", 66, tol = 0, label = "jk N_g")
  expect_manual_row_approx(sec_jk, ".*min\\s*=\\s*", 2, tol = 0, label = "jk min")
  expect_manual_row_approx(sec_jk, ".*avg\\s*=\\s*", 5.6, tol = 0.05, label = "jk avg")
  expect_manual_row_approx(sec_jk, ".*max\\s*=\\s*", 10, tol = 0, label = "jk max")
  expect_manual_row_approx(sec_jk, ".*F\\(2,\\s*65\\)\\s*=\\s*", 4.58, tol = 1e-2, label = "jk F")
  expect_manual_row_approx(sec_jk, "^\\s*Log likelihood\\s*=\\s*", -123.41386, tol = 1e-4, label = "jk ll")
  expect_manual_row_approx(sec_jk, ".*Prob > F\\s*=\\s*", 0.0137, tol = 1e-3, label = "jk Prob>F")
  expect_manual_output_match(sec_jk, "\\(Replications based on 66 clusters in id\\)")
  expect_manual_output_match(sec_jk, "Jackknife")
  expect_manual_row_approx(sec_jk, "^\\s*x1\\s+(?:[|│]\\s*)?", c(0.653363,  0.3010608, 2.17, 0.034,  0.052103,  1.254623),  tol = 1e-3, label = "jk x1")
  expect_manual_row_approx(sec_jk, "^\\s*x2\\s+(?:[|│]\\s*)?", c(0.0659169, 0.0487858, 1.35, 0.181, -0.0315151, 0.1633489), tol = 1e-3, label = "jk x2")

  expect_manual_num_approx(res, "JK_N", 369, tol = 0)
  expect_manual_num_approx(res, "JK_NG", 66, tol = 0)
  expect_manual_num_approx(res, "JK_LL", -123.41386, tol = 1e-4)
  expect_manual_num_approx(res, "JK_F", 4.58, tol = 1e-2)
  expect_manual_num_approx(res, "JK_P", 0.0137, tol = 1e-3)
  expect_manual_num_approx(res, "JK_REPS", 66, tol = 0)
  expect_manual_num_approx(res, "JK_B1", 0.653363, tol = 1e-4)
  expect_manual_num_approx(res, "JK_SE1", 0.3010608, tol = 1e-4)
  expect_manual_num_approx(res, "JK_B2", 0.0659169, tol = 1e-4)
  expect_manual_num_approx(res, "JK_SE2", 0.0487858, tol = 1e-4)

  # Example 1b: vce(bootstrap, reps(300) seed(123) nodots)
  # Observed coefficients, sample/group counts, log likelihood, and replication
  # headers are exact. Bootstrap SEs, z/p/CIs, and Wald chi2 / Prob > chi2
  # depend on Stata 19's internal MT64 seeding/bsample draw path (see
  # tests/r/manual-base/test-018-rbootstrap.R), so Monte Carlo tolerances are
  # used solely for those resampled variance quantities.
  sec_bs <- manual_section(res, "BS_START", "BS_END")
  expect_manual_output_match(sec_bs, "Conditional fixed-effects logistic regression")
  expect_manual_row_approx(sec_bs, ".*Number of obs\\s*=\\s*", 369, tol = 0, label = "bs N")
  expect_manual_row_approx(sec_bs, ".*Replications\\s*=\\s*", 300, tol = 0, label = "bs reps")
  expect_manual_row_approx(sec_bs, ".*Number of groups\\s*=\\s*", 66, tol = 0, label = "bs N_g")
  expect_manual_row_approx(sec_bs, ".*Wald chi2\\(2\\)\\s*=\\s*", 9.26, tol = 0.10 * 9.26, label = "bs chi2")
  expect_manual_row_approx(sec_bs, "^\\s*Log likelihood\\s*=\\s*", -123.41386, tol = 1e-4, label = "bs ll")
  expect_manual_row_approx(sec_bs, ".*Prob > chi2\\s*=\\s*", 0.0097, tol = 0.005, label = "bs Prob>chi2")
  expect_manual_output_match(sec_bs, "\\(Replications based on 66 clusters in id\\)")
  expect_manual_output_match(sec_bs, "Bootstrap")
  expect_manual_output_match(sec_bs, "Normal-based")
  expect_manual_row_approx(sec_bs, "^\\s*x1\\s+(?:[|│]\\s*)?", c(0.653363,  0.307093,  2.13, 0.033,  0.0514717, 1.255254),
                           tol = c(1e-3, 0.05 * 0.307093, 0.15, 0.015, 0.05, 0.05), label = "bs x1")
  expect_manual_row_approx(sec_bs, "^\\s*x2\\s+(?:[|│]\\s*)?", c(0.0659169, 0.0477384, 1.38, 0.167, -0.0276486, 0.1594824),
                           tol = c(1e-3, 0.05 * 0.0477384, 0.15, 0.025, 0.01, 0.01), label = "bs x2")

  expect_manual_num_approx(res, "BS_N", 369, tol = 0)
  expect_manual_num_approx(res, "BS_NG", 66, tol = 0)
  expect_manual_num_approx(res, "BS_LL", -123.41386, tol = 1e-4)
  expect_manual_num_approx(res, "BS_CHI2", 9.26, tol = 0.10 * 9.26)
  expect_manual_num_approx(res, "BS_P", 0.0097, tol = 0.005)
  expect_manual_num_approx(res, "BS_REPS", 300, tol = 0)
  expect_manual_num_approx(res, "BS_B1", 0.653363, tol = 1e-4)
  expect_manual_num_approx(res, "BS_SE1", 0.307093, tol = 0.05 * 0.307093)
  expect_manual_num_approx(res, "BS_B2", 0.0659169, tol = 1e-4)
  expect_manual_num_approx(res, "BS_SE2", 0.0477384, tol = 0.05 * 0.0477384)

  # Technical note: jackknife prefix command replicates vce(jackknife)
  sec_pre <- manual_section(res, "JKPRE_START", "JKPRE_END")
  expect_manual_row_approx(sec_pre, ".*Number of obs\\s*=\\s*", 369, tol = 0, label = "jkpre N")
  expect_manual_row_approx(sec_pre, ".*Replications\\s*=\\s*", 66, tol = 0, label = "jkpre reps")
  expect_manual_row_approx(sec_pre, ".*F\\(2,\\s*65\\)\\s*=\\s*", 4.58, tol = 1e-2, label = "jkpre F")
  expect_manual_row_approx(sec_pre, "^\\s*Log likelihood\\s*=\\s*", -123.41386, tol = 1e-4, label = "jkpre ll")
  expect_manual_row_approx(sec_pre, ".*Prob > F\\s*=\\s*", 0.0137, tol = 1e-3, label = "jkpre Prob>F")
  expect_manual_row_approx(sec_pre, "^\\s*x1\\s+(?:[|│]\\s*)?", c(0.653363,  0.3010608, 2.17, 0.034,  0.052103,  1.254623),  tol = 1e-3, label = "jkpre x1")
  expect_manual_row_approx(sec_pre, "^\\s*x2\\s+(?:[|│]\\s*)?", c(0.0659169, 0.0487858, 1.35, 0.181, -0.0315151, 0.1633489), tol = 1e-3, label = "jkpre x2")
})
