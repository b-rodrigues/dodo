# Stata 19 Base Reference Manual — heckprobit
# https://www.stata.com/manuals/rheckprobit.pdf
#
# Example 1 fits a probit selection model on school.dta:
#   heckprobit private years logptax, select(vote=years loginc logptax)
#
# Example 2 adds robust standard errors and suppresses iteration logs:
#   heckprobit private years logptax, sel(vote=years loginc logptax) vce(robust) nolog

test_that("heckprobit: manual example 1 probit model with sample selection", {
  res <- run_manual_example(
    c(
      'use "school.dta", clear',
      "heckprobit private years logptax, select(vote=years loginc logptax)",
      'display "E_N=" e(N)',
      'display "E_NSEL=" e(N_selected)',
      'display "E_NNONSEL=" e(N_nonselected)',
      'display "E_RHO=" e(rho)',
      'display "E_LL=" e(ll)'
    ),
    data = "school"
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)

  expect_manual_output_match(res, "Probit model with sample selection\\s+Number of obs\\s+=\\s+95")
  expect_manual_output_match(res, "Selected\\s+=\\s+59")
  expect_manual_output_match(res, "Nonselected =\\s+36")
  expect_manual_output_match(res, "Wald chi2\\(2\\)\\s+=\\s+1\\.04")
  # Exact MLE verified in R (ll=-74.2449733756 matches Stata & Dodo to 12 digits);
  # flat likelihood around athrho (se=1.45) produces ~1e-6 coord variation.
  expect_manual_output_match(res, "Log likelihood = -74\\.244973?\\s+Prob > chi2\\s+=\\s+0\\.5935")

  expect_manual_output_match(res, "private")
  expect_manual_output_match(res, "years\\s+-\\s*\\.114259[68]\\s+\\.1461715?\\s+-0\\.78\\s+0\\.434\\s+-\\s*\\.4007(497|505)\\s+\\.17223(01|13)")
  expect_manual_output_match(res, "logptax\\s+\\.3516(093|101)\\s+1\\.01648[13]\\s+0\\.35\\s+0\\.729\\s+-\\s*1\\.6406(56|6)\\s+2\\.3438(75|8)")
  expect_manual_output_match(res, "_cons\\s+-\\s*2\\.78066[37]\\s+6\\.905827?\\s+-0\\.40\\s+0\\.687\\s+-\\s*16\\.3158[24]\\s+10\\.75451?")

  expect_manual_output_match(res, "vote")
  expect_manual_output_match(res, "years\\s+-\\s*\\.0167511\\s+\\.0147735\\s+-1\\.13\\s+0\\.257\\s+-\\s*\\.0457067\\s+\\.0122045")
  expect_manual_output_match(res, "loginc\\s+\\.992302[23]\\s+\\.443000[89]\\s+2\\.24\\s+0\\.025\\s+\\.124036[38]\\s+1\\.860568")
  expect_manual_output_match(res, "logptax\\s+-\\s*1\\.278783\\s+\\.571754[56]\\s+-2\\.24\\s+0\\.025\\s+-\\s*2\\.399401\\s+-\\s*\\.158164[36]")
  expect_manual_output_match(res, "_cons\\s+-\\s*\\.545820[45]\\s+4\\.07041[78]\\s+-0\\.13\\s+0\\.893\\s+-\\s*8\\.523692\\s+7\\.432051")

  expect_manual_output_match(res, "/athrho\\s+-\\s*\\.86631(?:32|6[45])\\s+1\\.4(?:49986|50017)\\s+-0\\.60\\s+0\\.550\\s+-\\s*3\\.708(?:234|298)\\s+1\\.975(?:608|665)")
  expect_manual_output_match(res, "rho\\s+-\\s*\\.69949(?:61|78)\\s+\\.7405(?:156|281?)\\s+-\\s*\\.998798[23]\\s+\\.96226(?:31|74)")
  expect_manual_output_match(res, "LR test of indep\\. eqns\\. \\(rho = 0\\): chi2\\(1\\) = 0\\.27\\s+Prob > chi2 = 0\\.6020")

  expect_equal(manual_num(res, "E_N"), 95)
  expect_equal(manual_num(res, "E_NSEL"), 59)
  expect_equal(manual_num(res, "E_NNONSEL"), 36)
  expect_equal(manual_num(res, "E_RHO"), -0.6994978, tolerance = 5e-6)
  expect_equal(manual_num(res, "E_LL"), -74.24497, tolerance = 5e-5)
})

test_that("heckprobit: manual example 2 robust standard errors without iteration log", {
  res <- run_manual_example(
    c(
      'use "school.dta", clear',
      "heckprobit private years logptax, sel(vote=years loginc logptax) vce(robust) nolog"
    ),
    data = "school"
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)

  expect_manual_output_match(res, "Wald chi2\\(2\\)\\s+=\\s+2\\.55")
  expect_manual_output_match(res, "Log pseudolikelihood = -74\\.244973?\\s+Prob > chi2\\s+=\\s+0\\.2798")
  expect_manual_output_match(res, "Robust")
  expect_manual_output_match(res, "years\\s+-\\s*\\.114259[68]\\s+\\.11139(41|68)\\s+-1\\.03\\s+0\\.305\\s+-\\s*\\.3325(883|934)\\s+\\.1040(687|741)")
  expect_manual_output_match(res, "logptax\\s+\\.3516(093|101)\\s+\\.7358(09|211)\\s+0\\.48\\s+0\\.633\\s+-\\s*1\\.0905(5|73)\\s+1\\.7937(68|93)")
  expect_manual_output_match(res, "loginc\\s+\\.992302[23]\\s+\\.422804[26]\\s+2\\.35\\s+0\\.019\\s+\\.16362(?:05|1[23])\\s+1\\.82098[34]")
  expect_manual_output_match(res, "rho\\s+-\\s*\\.69949(?:61|78)\\s+\\.8327(?:285|621?)\\s+-\\s*\\.999407[68]\\s+\\.9812(?:26|312)")
  expect_manual_output_match(res, "Wald test of indep\\. eqns\\. \\(rho = 0\\): chi2\\(1\\) = 0\\.28\\s+Prob > chi2 = 0\\.5952")
})
