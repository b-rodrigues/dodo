# Stata 19 Choice Models Reference Manual — cmrologit
# https://www.stata.com/manuals/cmcmrologit.pdf

test_that("CM manual 008 cmrologit: job 1 vignette ranking and predict first-choice probs", {
  res <- run_manual_example(
    c(
      'use "evignet.dta", clear',
      "cmset caseid, noalternatives",
      'display "FIT1"',
      "cmrologit pref i.female age i.grades i.edufit i.workexp i.boardexp if job==1",
      'display "E_CMD=" e(cmd)',
      'display "E_N=" e(N)',
      'display "E_N_CASE=" e(N_case)',
      'display "E_LL=" %16.10f e(ll)',
      'display "E_CHI2=" %16.10f e(chi2)',
      'display "E_DF_M=" e(df_m)',
      'display "PRED1"',
      "predict p if e(sample)",
      "sort caseid pref p",
      "list pref p grades edufit workexp boardexp if caseid==7, noobs"
    ),
    data = "evignet"
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)

  sf <- manual_section(res, "FIT1", "PRED1")
  expect_manual_output_match(sf, "Rank-ordered logit choice model")
  expect_manual_output_match(sf, "Case ID variable:\\s+caseid")
  expect_manual_output_match(sf, "Number of obs\\s*=\\s*80")
  expect_manual_output_match(sf, "Number of cases\\s*=\\s*8")
  expect_manual_output_match(sf, "Ties adjustment: No ties in data")
  expect_manual_output_match(sf, "LR chi2\\(7\\)\\s*=\\s*55\\.01")
  expect_manual_output_match(sf, "Log likelihood\\s*=\\s*-67\\.90566")
  expect_manual_row_approx(sf, "^\\s*yes\\s+", c(-0.4554119, 0.3615579, -1.26, 0.208, -1.164052, 0.2532285), tol = 1e-4)
  expect_manual_row_approx(sf, "^\\s*age\\s+", c(-0.0851138, 0.0822504, -1.03, 0.301, -0.2463216, 0.0760939), tol = 1e-4)
  expect_manual_row_approx(sf, "^\\s*A/B\\s+", c(3.144718, 0.6200539, 5.07, 0.000, 1.929434, 4.360001), tol = 1e-4)
  expect_manual_row_approx(sf, "^\\s*yes\\s+", c(0.7638799, 0.3613688, 2.11, 0.035, 0.0556102, 1.47215), tol = 1e-4)
  expect_manual_row_approx(sf, "^\\s*internship\\s+", c(1.89448, 0.6298646, 3.01, 0.003, 0.6599679, 3.128992), tol = 1e-4)
  expect_manual_row_approx(sf, "^\\s*one year\\s+", c(2.9124, 0.6203927, 4.69, 0.000, 1.696452, 4.128347), tol = 1e-4)
  expect_manual_row_approx(sf, "^\\s*yes\\s+", c(0.8102527, 0.3972321, 2.04, 0.041, 0.031692, 1.588813), tol = 1e-4)
  expect_equal(manual_tag(sf, "E_CMD"), "cmrologit")
  expect_equal(manual_num(sf, "E_N"), 80)
  expect_equal(manual_num(sf, "E_N_CASE"), 8)
  expect_manual_num_approx(sf, "E_LL", -67.905657, tol = 1e-4)
  expect_manual_num_approx(sf, "E_CHI2", 55.01, tol = 0.02)
  expect_equal(manual_num(sf, "E_DF_M"), 7)

  sp <- manual_section(res, "PRED1")
  expect_manual_row_approx(sp, "^\\s*0\\s+", 0.0021934, tol = 1e-4)
  expect_manual_row_approx(sp, "^\\s*1\\s+", 0.0403597, tol = 1e-4)
  expect_manual_row_approx(sp, "^\\s*2\\s+", 0.0226441, tol = 1e-4)
  expect_manual_row_approx(sp, "^\\s*3\\s+", 0.2642474, tol = 1e-4)
  expect_manual_row_approx(sp, "^\\s*4\\s+", 0.0322894, tol = 1e-4)
  expect_manual_row_approx(sp, "^\\s*5\\s+", 0.1505625, tol = 1e-4)
  expect_manual_row_approx(sp, "^\\s*6\\s+", 0.4602626, tol = 1e-4)
})

test_that("CM manual 008 cmrologit: firmsize interactions, clustered efron, hausman, reverse", {
  res <- run_manual_example(
    c(
      'use "evignet.dta", clear',
      "cmset caseid, noalternatives",
      'display "FIRMSIZE"',
      "generate firmsize = employer",
      "cmrologit pref i.edufit i.grades i.workexp c.firmsize#(1.edufit 1.grades 1.workexp 2.workexp 1.boardexp) if job==1, nolog",
      "testparm c.firmsize#(i.edufit i.grades i.workexp i.boardexp)",
      'display "TP1_CHI2=" %12.6f r(chi2)',
      'display "TP1_DF=" r(df)',
      'display "TP1_P=" %12.6f r(p)',
      'display "CLUSTER"',
      "cmrologit pref job##(i.female i.grades i.edufit i.workexp), vce(cluster employer) nolog",
      "testparm job#(i.female i.grades i.edufit i.workexp)",
      'display "TP2_CHI2=" %12.6f r(chi2)',
      'display "TP2_DF=" r(df)',
      'display "TP2_P=" %12.6f r(p)',
      'display "HAUSMAN"',
      "cmrologit pref age i.female i.edufit i.grades i.boardexp if job==1, nolog",
      "estimates store Ranking",
      "by caseid (pref), sort: generate best = (pref == pref[_N]) if job==1",
      "by caseid (pref), sort: assert pref[_N-1] != pref[_N] if job==1",
      "cmrologit best age i.edufit i.grades i.boardexp if job==1, nolog",
      "estimates store Choice",
      "clogit best age i.edufit i.grades i.boardexp if job==1, group(caseid) nolog",
      "hausman Choice Ranking",
      'display "HAUS_CHI2=" %12.6f r(chi2)',
      'display "HAUS_P=" %12.6f r(p)',
      'display "REVERSE"',
      # Note: cmcmrologit.txt lines 748-762 displays 5 factor rows (A/B, yes, internship,
      # one year, yes) with AIC=97.817471, BIC=107.17348 (N=48), confirming Stata ran i.
      "cmrologit pref i.grades i.edufit i.workexp i.boardexp if job==1 & pref!=0",
      "estimates store Original",
      "cmrologit pref i.grades i.edufit i.workexp i.boardexp if job==1 & pref!=0, reverse",
      "estimates store Reversed",
      "estimates table Original Reversed, stats(aic bic)"
    ),
    data = "evignet"
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)

  s1 <- manual_section(res, "FIRMSIZE", "CLUSTER")
  expect_manual_output_match(s1, "LR chi2\\(9\\)\\s*=\\s*57\\.84")
  expect_manual_output_match(s1, "Log likelihood\\s*=\\s*-66\\.49266")
  expect_manual_row_approx(s1, "^\\s*A/B\\s+", c(6.657894, 2.401567, 2.77, 0.006), tol = 1e-3)
  expect_manual_num_approx(s1, "TP1_CHI2", 7.48, tol = 0.02)
  expect_equal(manual_num(s1, "TP1_DF"), 5)
  expect_manual_num_approx(s1, "TP1_P", 0.1871, tol = 0.002)

  s2 <- manual_section(res, "CLUSTER", "HAUSMAN")
  expect_manual_output_match(s2, "Number of obs\\s*=\\s*290")
  expect_manual_output_match(s2, "Number of cases\\s*=\\s*29")
  expect_manual_output_match(s2, "Ties adjustment:\\s+efron")
  expect_manual_output_match(s2, "Log pseudolikelihood\\s*=\\s*-296\\.08")
  expect_manual_output_match(s2, "Wald chi2\\(15\\)\\s*=\\s*93\\.03")
  expect_manual_output_match(s2, "22 clusters in employer")
  expect_manual_row_approx(s2, "^\\s*A/B\\s+", c(2.847569, 0.8087366, 3.52, 0.000), tol = 1e-3)
  expect_manual_num_approx(s2, "TP2_CHI2", 18.01, tol = 0.05)
  expect_equal(manual_num(s2, "TP2_DF"), 10)
  expect_manual_num_approx(s2, "TP2_P", 0.0548, tol = 0.002)

  s3 <- manual_section(res, "HAUSMAN", "REVERSE")
  expect_manual_output_match(s3, "Log likelihood\\s*=\\s*-82\\.33537")
  expect_manual_output_match(s3, "Log likelihood\\s*=\\s*-16\\.25952")
  expect_manual_num_approx(s3, "HAUS_CHI2", 2.37, tol = 0.02)
  expect_manual_num_approx(s3, "HAUS_P", 0.6672, tol = 0.005)

  s4 <- manual_section(res, "REVERSE")
  expect_manual_row_approx(s4, "^\\s*(?:A/B|grades)\\s+", c(1.9842801, -1.2118836), tol = 1e-3)
  expect_manual_row_approx(s4, "^\\s*aic\\s+", c(97.817471, 101.24092), tol = 0.01)
  expect_manual_row_approx(s4, "^\\s*bic\\s+", c(107.17348, 110.59692), tol = 0.01)
})
