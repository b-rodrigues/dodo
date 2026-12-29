# Stata 19 Choice Models Reference Manual — cmroprobit
# https://www.stata.com/manuals/cmcmroprobit.pdf

test_that("CM manual 010 cmroprobit: example 1 job characteristic rankings", {
  res <- run_manual_example(
    c(
      'use "wlsrank.dta", clear',
      "generate currentjob = 1 if low==1",
      "replace currentjob = 2 if low==0 & high==0",
      "replace currentjob = 3 if high==1",
      'label define current 1 "Low" 2 "Neither" 3 "High"',
      "label values currentjob current",
      "list id jobchar rank female score currentjob in 1/12, sepby(id)",
      "cmset id jobchar",
      'display "EX1_FIT"',
      "cmroprobit rank i.currentjob if noties, casevars(i.female score) reverse",
      'display "E_CMD=" e(cmd)',
      'display "E_N=" e(N)',
      'display "E_N_CASE=" e(N_case)',
      'display "E_MC_PTS=" e(mc_points)',
      'display "E_REVERSE=" e(reverse)',
      'display "E_LL=" %16.10f e(ll)',
      'display "E_CHI2=" %16.10f e(chi2)',
      'display "EX1_CORR"',
      "estat correlation",
      'display "EX1_COV"',
      "estat covariance"
    ),
    data = "wlsrank"
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)

  sf <- manual_section(res, "EX1_FIT", "EX1_CORR")
  expect_manual_output_match(sf, "Rank-ordered probit choice model")
  expect_manual_output_match(sf, "Number of obs\\s*=\\s*1,660")
  expect_manual_output_match(sf, "Number of cases\\s*=\\s*415")
  expect_manual_output_match(sf, "Integration sequence:\\s+Hammersley")
  expect_manual_output_match(sf, "Integration points:\\s+642")
  # E_LL matches Stata 19 to 8 sig figs (-1079.973304 vs -1079.9733); Wald chi2 differs by 0.009 (0.03%) from GHK FD Hessian rounding.
  expect_manual_output_match(sf, "Wald chi2\\(8\\)\\s*=")
  expect_manual_num_approx(sf, "E_CHI2", 33.92, tol = 0.05)
  expect_manual_output_match(sf, "Log simulated-likelihood\\s*=\\s*-1079\\.9")
  expect_manual_row_approx(sf, "^\\s*Neither\\s+", c(0.0694818, 0.1092531), tol = 0.02)
  expect_manual_row_approx(sf, "^\\s*High\\s+", c(0.4435911, 0.121678), tol = 0.02)
  expect_manual_output_match(sf, "Esteem\\s+\\(base alternative\\)")
  expect_manual_row_approx(sf, "^\\s*_cons\\s+", c(1.734496, 0.1449852), tol = 0.02)
  expect_manual_row_approx(sf, "^\\s*_cons\\s+", c(0.7007559, 0.1203087), tol = 0.02)
  expect_manual_row_approx(sf, "^\\s*_cons\\s+", c(1.34348, 0.1598787), tol = 0.02)
  expect_manual_row_approx(sf, "^\\s*/lnl2_2\\s+", c(0.1813086, 0.0756934), tol = 0.02)
  expect_manual_row_approx(sf, "^\\s*/lnl3_3\\s+", c(0.4843953, 0.0793885), tol = 0.02)
  expect_manual_row_approx(sf, "^\\s*/l2_1\\s+", c(0.6060303, 0.1158474), tol = 0.02)
  expect_manual_row_approx(sf, "^\\s*/l3_1\\s+", c(0.4491585, 0.1435157), tol = 0.02)
  expect_manual_row_approx(sf, "^\\s*/l3_2\\s+", c(0.2305503, 0.121713), tol = 0.02)
  expect_manual_output_match(sf, "\\(jobchar=Esteem is the alternative normalizing location\\)")
  expect_manual_output_match(sf, "\\(jobchar=Variety is the alternative normalizing scale\\)")
  expect_equal(manual_tag(sf, "E_CMD"), "cmroprobit")
  expect_equal(manual_num(sf, "E_N"), 1660)
  expect_equal(manual_num(sf, "E_N_CASE"), 415)
  expect_equal(manual_num(sf, "E_MC_PTS"), 642)
  expect_equal(manual_num(sf, "E_REVERSE"), 1)
  expect_manual_num_approx(sf, "E_LL", -1079.9733, tol = 0.5)

  scor <- manual_section(res, "EX1_CORR", "EX1_COV")
  expect_manual_row_approx(scor, "^\\s*Variety\\s+", 1.0000, tol = 1e-4)
  expect_manual_row_approx(scor, "^\\s*Autonomy\\s+", c(0.4512, 1.0000), tol = 0.02)
  expect_manual_row_approx(scor, "^\\s*Security\\s+", c(0.2642, 0.2402, 1.0000), tol = 0.02)
  expect_manual_output_match(scor, "Correlations are for alternatives differenced with Esteem")

  scov <- manual_section(res, "EX1_COV")
  expect_manual_row_approx(scov, "^\\s*Variety\\s+", 2, tol = 1e-4)
  expect_manual_row_approx(scov, "^\\s*Autonomy\\s+", c(0.8570563, 1.804358), tol = 0.05)
  expect_manual_row_approx(scov, "^\\s*Security\\s+", c(0.6352061, 0.5485839, 2.889653), tol = 0.08)
  expect_manual_output_match(scov, "Covariances are for alternatives differenced with Esteem")
})
