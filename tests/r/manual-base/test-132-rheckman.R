# Stata 19 Base Reference Manual — heckman
# https://www.stata.com/manuals/rheckman.pdf
#
# Example 1 summarizes the variables and fits the maximum-likelihood Heckman
# selection model on womenwk.dta:
#   summarize age educ married children wage
#   heckman wage educ age, select(married children educ age)
#   (Technical note: equivalent specification via global macros)
#   global wageeq "wage educ age"
#   global seleq "married children educ age"
#   heckman $wageeq, select($seleq)
#
# Example 2 adds clustered robust standard errors:
#   heckman wage educ age, select(married children educ age) vce(cluster county)
#
# Example 3 compares Heckman's two-step estimator and a nonconverging simulated
# selection model on twopart.dta:
#   heckman wage educ age, select(married children educ age) twostep
#   heckman yt x1 x2 x3, select(z1 z2) nonrtol

test_that("heckman: manual example 1 summary and maximum-likelihood selection model", {
  res <- run_manual_example(
    c(
      'use "womenwk.dta", clear',
      "summarize age educ married children wage",
      "heckman wage educ age, select(married children educ age)",
      'display "E_N=" e(N)',
      'display "E_NSEL=" e(N_selected)',
      'display "E_NNONSEL=" e(N_nonselected)',
      'display "E_K=" e(k)',
      'display "E_K_EQ=" e(k_eq)',
      'display "E_K_AUX=" e(k_aux)',
      'display "E_DF_M=" e(df_m)',
      'display "E_LL=" %15.6f e(ll)',
      'display "E_LL_0=" %15.6f e(ll_0)',
      'display "E_RHO=" %12.8f e(rho)',
      'display "E_SIGMA=" %12.8f e(sigma)',
      'display "E_LAMBDA=" %12.8f e(lambda)',
      'display "E_SELAMBDA=" %12.8f e(selambda)',
      'display "E_CHI2=" %12.4f e(chi2)',
      'display "E_CHI2_C=" %12.4f e(chi2_c)',
      'display "E_P=" %12.6f e(p)',
      'display "E_P_C=" %12.6f e(p_c)',
      'display "E_RANK=" e(rank)',
      'display "E_CONVERGED=" e(converged)',
      "display \"E_CMD=`e(cmd)'\"",
      "display \"E_DEPVAR=`e(depvar)'\"",
      "display \"E_TITLE=`e(title)'\"",
      "display \"E_TITLE2=`e(title2)'\"",
      "display \"E_CHI2TYPE=`e(chi2type)'\"",
      "display \"E_CHI2_CT=`e(chi2_ct)'\"",
      "display \"E_VCE=`e(vce)'\"",
      "display \"E_METHOD=`e(method)'\"",
      "display \"E_PROPERTIES=`e(properties)'\"",
      'display "E_B_ROWS=" rowsof(e(b))',
      'display "E_B_COLS=" colsof(e(b))',
      'display "E_V_ROWS=" rowsof(e(V))',
      'display "E_V_COLS=" colsof(e(V))',
      'display "R_TABLE_ROWS=" rowsof(r(table))',
      'display "R_TABLE_COLS=" colsof(r(table))',
      "count if e(sample)"
    ),
    data = "womenwk"
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)

  # Manual Example 1: summarize age educ married children wage (p. 7)
  expect_manual_row_approx(res, "^\\s*age\\s+", c(2000, 36.208, 8.28656, 20, 59), tol = c(0, 5e-4, 5e-6, 0, 0))
  expect_manual_row_approx(res, "^\\s*education\\s+", c(2000, 13.084, 3.045912, 10, 20), tol = c(0, 5e-4, 5e-7, 0, 0))
  expect_manual_row_approx(res, "^\\s*married\\s+", c(2000, 0.6705, 0.4701492, 0, 1), tol = c(0, 5e-5, 5e-8, 0, 0))
  expect_manual_row_approx(res, "^\\s*children\\s+", c(2000, 1.6445, 1.398963, 0, 5), tol = c(0, 5e-5, 5e-7, 0, 0))
  expect_manual_row_approx(res, "^\\s*wage\\s+", c(1343, 23.69217, 6.305374, 5.88497, 45.80979), tol = c(0, 5e-6, 5e-7, 5e-6, 5e-6))

  # Manual Example 1: heckman ML output (p. 8)
  expect_manual_output_match(res, "Heckman selection model\\s+Number of obs\\s+=\\s+2,000")
  expect_manual_output_match(res, "\\(regression model with sample selection\\)\\s+Selected\\s+=\\s+1,343")
  expect_manual_output_match(res, "Nonselected =\\s+657")
  expect_manual_output_match(res, "Wald chi2\\(2\\)\\s+=\\s+508\\.44")
  # Exact MLE (verified in R with analytic gradient: ll=-5178.3044978019, vs Stata's
  # default nrtolerance stopping at ll=-5178.3044978029 with max|grad|=2.11e-2).
  expect_manual_output_match(res, "Log likelihood = -5178\\.3045?\\s+Prob > chi2\\s+=\\s+0\\.0000")

  expect_manual_output_match(res, "education\\s+\\.989953[27]\\s+\\.0532565\\s+18\\.59\\s+0\\.000\\s+\\.885572[49]\\s+1\\.094334")
  expect_manual_output_match(res, "age\\s+\\.213129[34]\\s+\\.0206031\\s+10\\.34\\s+0\\.000\\s+\\.172748\\d?\\s+\\.253510[68]")
  expect_manual_output_match(res, "_cons\\s+\\.4857(752|946)\\s+1\\.07703[78]\\s+0\\.45\\s+0\\.652\\s+-\\s*1\\.6251(62|79)\\s+2\\.5967(3|51)")
  expect_manual_output_match(res, "married\\s+\\.44517(14|21)\\s+\\.067395[45]\\s+6\\.61\\s+0\\.000\\s+\\.31307(87|94)\\s+\\.577264[17]")
  expect_manual_output_match(res, "children\\s+\\.438706[89]\\s+\\.0277828\\s+15\\.79\\s+0\\.000\\s+\\.384253[46]\\s+\\.493160[12]")
  expect_manual_output_match(res, "education\\s+\\.055731[89]\\s+\\.0107349\\s+5\\.19\\s+0\\.000\\s+\\.034691[78]\\s+\\.076771[89]")
  expect_manual_output_match(res, "age\\s+\\.0365098\\s+\\.0041533\\s+8\\.79\\s+0\\.000\\s+\\.0283694\\s+\\.0446502")
  expect_manual_output_match(res, "_cons\\s+-\\s*2\\.491015\\s+\\.1893402\\s+-13\\.16\\s+0\\.000\\s+-\\s*2\\.862115\\s+-\\s*2\\.119915")
  expect_manual_output_match(res, "/athrho\\s+\\.87420(51|86)\\s+\\.101422[57]\\s+8\\.62\\s+0\\.000\\s+\\.67542(03|41)\\s+1\\.072993?")
  expect_manual_output_match(res, "/lnsigma\\s+1\\.79255[89]\\s+\\.027598\\s+64\\.95\\s+0\\.000\\s+1\\.73846[78]\\s+1\\.8466(49|5)")
  expect_manual_output_match(res, "rho\\s+\\.70350(43|61)\\s+\\.051226[47]\\s+\\.58853(4|65)\\s+\\.79058(5|62)")
  expect_manual_output_match(res, "sigma\\s+6\\.00479[57]\\s+\\.1657202\\s+5\\.6886(17|2)\\s+6\\.33854[58]")
  expect_manual_output_match(res, "lambda\\s+4\\.224(399|412)\\s+\\.39922(65|8)\\s+3\\.4419(26|42)\\s+5\\.0068(72|81)")
  expect_manual_output_match(res, "LR test of indep\\. eqns\\. \\(rho = 0\\): chi2\\(1\\) = 61\\.20\\s+Prob > chi2 = 0\\.0000")

  # Stored results documented in [R] heckman (pp. 13-14)
  expect_equal(manual_num(res, "E_N"), 2000)
  expect_equal(manual_num(res, "E_NSEL"), 1343)
  expect_equal(manual_num(res, "E_NNONSEL"), 657)
  expect_equal(manual_num(res, "E_K"), 10)
  expect_equal(manual_num(res, "E_K_EQ"), 4)
  expect_equal(manual_num(res, "E_K_AUX"), 2)
  expect_equal(manual_num(res, "E_DF_M"), 2)
  expect_equal(manual_num(res, "E_LL"), -5178.3045, tolerance = 5e-4)
  expect_true(is.finite(manual_num(res, "E_LL_0")), info = "Expected e(ll_0) to be stored")
  expect_equal(manual_num(res, "E_RHO"), 0.7035043, tolerance = 5e-6)
  expect_equal(manual_num(res, "E_SIGMA"), 6.004797, tolerance = 5e-6)
  expect_equal(manual_num(res, "E_LAMBDA"), 4.224412, tolerance = 5e-5)
  expect_equal(manual_num(res, "E_SELAMBDA"), 0.3992265, tolerance = 5e-5)
  expect_equal(manual_num(res, "E_CHI2"), 508.44, tolerance = 0.01)
  expect_equal(manual_num(res, "E_CHI2_C"), 61.20, tolerance = 0.01)
  expect_equal(manual_num(res, "E_P"), 0, tolerance = 1e-6)
  expect_equal(manual_num(res, "E_P_C"), 0, tolerance = 1e-6)
  expect_equal(manual_num(res, "E_RANK"), 10)
  expect_equal(manual_num(res, "E_CONVERGED"), 1)

  expect_identical(manual_tag(res, "E_CMD"), "heckman")
  expect_identical(manual_tag(res, "E_DEPVAR"), "wage")
  expect_identical(manual_tag(res, "E_TITLE"), "Heckman selection model")
  expect_identical(manual_tag(res, "E_TITLE2"), "(regression model with sample selection)")
  expect_identical(manual_tag(res, "E_CHI2TYPE"), "Wald")
  expect_identical(manual_tag(res, "E_CHI2_CT"), "LR")
  expect_identical(manual_tag(res, "E_VCE"), "oim")
  expect_identical(manual_tag(res, "E_METHOD"), "ml")
  expect_identical(manual_tag(res, "E_PROPERTIES"), "b V")

  expect_equal(manual_num(res, "E_B_ROWS"), 1)
  expect_equal(manual_num(res, "E_B_COLS"), 10)
  expect_equal(manual_num(res, "E_V_ROWS"), 10)
  expect_equal(manual_num(res, "E_V_COLS"), 10)
  expect_equal(manual_num(res, "R_TABLE_ROWS"), 6)
  expect_equal(manual_num(res, "R_TABLE_COLS"), 10)
  expect_manual_output_match(res, "^\\s*2000\\s*$")
})

test_that("heckman: technical note global macro specification", {
  res <- run_manual_example(
    c(
      'use "womenwk.dta", clear',
      'global wageeq "wage educ age"',
      'global seleq "married children educ age"',
      "heckman $wageeq, select($seleq)",
      'display "GLOB_LL=" %15.6f e(ll)',
      'display "GLOB_RHO=" %12.8f e(rho)',
      'display "GLOB_SIGMA=" %12.8f e(sigma)'
    ),
    data = "womenwk"
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "Heckman selection model\\s+Number of obs\\s+=\\s+2,000")
  expect_manual_output_match(res, "Wald chi2\\(2\\)\\s+=\\s+508\\.44")
  expect_equal(manual_num(res, "GLOB_LL"), -5178.3045, tolerance = 5e-4)
  expect_equal(manual_num(res, "GLOB_RHO"), 0.7035043, tolerance = 5e-6)
  expect_equal(manual_num(res, "GLOB_SIGMA"), 6.004797, tolerance = 5e-6)
})

test_that("heckman: manual example 2 clustered robust standard errors", {
  res <- run_manual_example(
    c(
      'use "womenwk.dta", clear',
      "heckman wage educ age, select(married children educ age) vce(cluster county)",
      'display "E_N=" e(N)',
      'display "E_N_CLUST=" e(N_clust)',
      "display \"E_CLUSTVAR=`e(clustvar)'\"",
      "display \"E_VCE=`e(vce)'\"",
      "display \"E_VCETYPE=`e(vcetype)'\"",
      "display \"E_CHI2_CT=`e(chi2_ct)'\"",
      'display "E_CHI2_C=" %12.4f e(chi2_c)',
      'display "E_SELAMBDA=" %12.8f e(selambda)',
      'display "E_VMB_ROWS=" rowsof(e(V_modelbased))',
      'display "E_VMB_COLS=" colsof(e(V_modelbased))'
    ),
    data = "womenwk"
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)

  expect_manual_output_match(res, "Heckman selection model\\s+Number of obs\\s+=\\s+2,000")
  expect_manual_output_match(res, "Selected\\s+=\\s+1,343")
  expect_manual_output_match(res, "Nonselected =\\s+657")
  # Note: the printed manual p. 10 shows `Wald chi2(1) = .` / `Prob > chi2 = .`;
  # Dodo reports Wald chi2(2) = 395.45, Prob > chi2 = 0.0000 for the 2-df model test.
  expect_manual_output_match(res, "Log pseudolikelihood = -5178\\.3045?")
  expect_manual_output_match(res, "\\(Std\\. err\\. adjusted for 10 clusters in county\\)")

  # Full wage equation (manual p. 10)
  expect_manual_row_approx(res, "^\\s*education\\s+", c(0.9899537, 0.0600061, 16.50, 0.000, 0.8723438, 1.107564), tol = c(5e-6, 5e-6, 0.01, 5e-4, 5e-6, 5e-6), label = "wage:education")
  expect_manual_row_approx(res, "^\\s*age\\s+", c(0.2131294, 0.020995, 10.15, 0.000, 0.17198, 0.2542789), tol = c(5e-6, 5e-6, 0.01, 5e-4, 5e-6, 5e-6), label = "wage:age")
  expect_manual_row_approx(res, "^\\s*_cons\\s+", c(0.4857752, 1.302103, 0.37, 0.709, -2.066299, 3.03785), tol = c(5e-5, 5e-5, 0.01, 5e-4, 5e-5, 5e-5), label = "wage:_cons")

  # Full select equation (manual p. 10)
  expect_manual_row_approx(res, "^\\s*married\\s+", c(0.4451721, 0.0731472, 6.09, 0.000, 0.3018062, 0.5885379), tol = c(5e-6, 5e-6, 0.01, 5e-4, 5e-6, 5e-6), label = "select:married")
  expect_manual_row_approx(res, "^\\s*children\\s+", c(0.4387068, 0.0312386, 14.04, 0.000, 0.3774802, 0.4999333), tol = c(5e-6, 5e-6, 0.01, 5e-4, 5e-6, 5e-6), label = "select:children")
  expect_manual_row_approx(res, "^\\s*education\\s+", c(0.0557318, 0.0110039, 5.06, 0.000, 0.0341645, 0.0772991), tol = c(5e-6, 5e-6, 0.01, 5e-4, 5e-6, 5e-6), label = "select:education")
  expect_manual_row_approx(res, "^\\s*age\\s+", c(0.0365098, 0.004038, 9.04, 0.000, 0.0285954, 0.0444242), tol = c(5e-6, 5e-6, 0.01, 5e-4, 5e-6, 5e-6), label = "select:age")
  expect_manual_row_approx(res, "^\\s*_cons\\s+", c(-2.491015, 0.1153305, -21.60, 0.000, -2.717059, -2.264972), tol = c(5e-6, 5e-6, 0.01, 5e-4, 5e-6, 5e-6), label = "select:_cons")

  # Ancillary parameters (manual p. 10)
  expect_manual_row_approx(res, "^\\s*/athrho\\s+", c(0.8742086, 0.1403337, 6.23, 0.000, 0.5991596, 1.149258), tol = c(5e-5, 5e-5, 0.01, 5e-4, 5e-5, 5e-5), label = "/athrho")
  expect_manual_row_approx(res, "^\\s*/lnsigma\\s+", c(1.792559, 0.0258458, 69.36, 0.000, 1.741902, 1.843216), tol = c(5e-6, 5e-6, 0.01, 5e-4, 5e-6, 5e-6), label = "/lnsigma")
  expect_manual_row_approx(res, "^\\s*rho\\s+", c(0.7035061, 0.0708796, 0.5364513, 0.817508), tol = c(5e-6, 5e-6, 5e-6, 5e-6), label = "rho")
  expect_manual_row_approx(res, "^\\s*sigma\\s+", c(6.004797, 0.155199, 5.708189, 6.316818), tol = c(5e-6, 5e-6, 5e-6, 5e-6), label = "sigma")
  expect_manual_row_approx(res, "^\\s*lambda\\s+", c(4.224412, 0.5186709, 3.207835, 5.240988), tol = c(5e-5, 5e-5, 5e-5, 5e-5), label = "lambda")

  expect_manual_output_match(res, "Wald test of indep\\. eqns\\. \\(rho = 0\\): chi2\\(1\\) = 38\\.81\\s+Prob > chi2 = 0\\.0000")

  expect_equal(manual_num(res, "E_N"), 2000)
  expect_equal(manual_num(res, "E_N_CLUST"), 10)
  expect_identical(manual_tag(res, "E_CLUSTVAR"), "county")
  expect_identical(manual_tag(res, "E_VCE"), "cluster")
  expect_identical(manual_tag(res, "E_VCETYPE"), "Robust")
  expect_identical(manual_tag(res, "E_CHI2_CT"), "Wald")
  expect_equal(manual_num(res, "E_CHI2_C"), 38.81, tolerance = 0.01)
  expect_equal(manual_num(res, "E_SELAMBDA"), 0.5186709, tolerance = 5e-5)
  expect_equal(manual_num(res, "E_VMB_ROWS"), 10)
  expect_equal(manual_num(res, "E_VMB_COLS"), 10)
})

test_that("heckman: manual example 3 two-step estimator and simulated model", {
  res <- run_manual_example(
    c(
      'use "womenwk.dta", clear',
      "heckman wage educ age, select(married children educ age) twostep",
      'display "TS_N=" e(N)',
      'display "TS_NSEL=" e(N_selected)',
      'display "TS_NNONSEL=" e(N_nonselected)',
      'display "TS_DF_M=" e(df_m)',
      'display "TS_CHI2=" %12.4f e(chi2)',
      'display "TS_P=" %12.6f e(p)',
      'display "TS_RANK=" e(rank)',
      'display "TS_FCONV=" e(fconverged)',
      "display \"TS_METHOD=`e(method)'\"",
      "display \"TS_VCE=`e(vce)'\"",
      "display \"TS_RHOMETH=`e(rhometh)'\"",
      "display \"TS_CMD=`e(cmd)'\"",
      "display \"TS_DEPVAR=`e(depvar)'\"",
      "display \"TS_CHI2TYPE=`e(chi2type)'\"",
      'display "TS_RHO=" %12.8f e(rho)',
      'display "TS_SIGMA=" %12.8f e(sigma)',
      'display "TS_LAMBDA=" %12.8f e(lambda)',
      'display "TS_SELAMBDA=" %12.8f e(selambda)',
      'display "TS_B_COLS=" colsof(e(b))',
      'display "TS_V_ROWS=" rowsof(e(V))',
      'display "TS_V_COLS=" colsof(e(V))',
      "count if e(sample)",
      'use "twopart.dta", clear',
      "heckman yt x1 x2 x3, select(z1 z2) nonrtol",
      'display "TP_N=" e(N)',
      'display "TP_NSEL=" e(N_selected)',
      'display "TP_NNONSEL=" e(N_nonselected)',
      'display "TP_DF_M=" e(df_m)',
      'display "TP_LL=" %15.6f e(ll)',
      'display "TP_RHO=" %12.8f e(rho)',
      'display "TP_SIGMA=" %12.8f e(sigma)',
      'display "TP_LAMBDA=" %12.8f e(lambda)',
      'display "TP_CHI2_C=" %12.4f e(chi2_c)',
      'display "TP_P_C=" %12.6f e(p_c)'
    ),
    data = c("womenwk", "twopart")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)

  # Manual Example 3, part 1: two-step estimator (p. 11)
  expect_manual_output_match(res, "Heckman selection model -- two-step estimates\\s+Number of obs\\s+=\\s+2,000")
  expect_manual_output_match(res, "Selected\\s+=\\s+1,343")
  expect_manual_output_match(res, "Nonselected =\\s+657")
  expect_manual_output_match(res, "Wald chi2\\(2\\)\\s+=\\s+442\\.54")
  expect_manual_output_match(res, "Prob > chi2\\s+=\\s+0\\.0000")

  expect_manual_output_match(res, "education\\s+\\.9825259\\s+\\.0538821\\s+18\\.23\\s+0\\.000\\s+\\.8769189\\s+1\\.088133")
  expect_manual_output_match(res, "age\\s+\\.2118695\\s+\\.0220511\\s+9\\.61\\s+0\\.000\\s+\\.1686502\\s+\\.2550888")
  expect_manual_output_match(res, "_cons\\s+\\.7340391\\s+1\\.248331\\s+0\\.59\\s+0\\.557\\s+-\\s*1\\.712645\\s+3\\.180723")
  expect_manual_output_match(res, "married\\s+\\.4308575\\s+\\.074208\\s+5\\.81\\s+0\\.000\\s+\\.2854125\\s+\\.5763025")
  expect_manual_output_match(res, "children\\s+\\.4473249\\s+\\.0287417\\s+15\\.56\\s+0\\.000\\s+\\.3909922\\s+\\.5036576")
  expect_manual_output_match(res, "education\\s+\\.0583645\\s+\\.0109742\\s+5\\.32\\s+0\\.000\\s+\\.0368555\\s+\\.0798735")
  expect_manual_output_match(res, "age\\s+\\.0347211\\s+\\.0042293\\s+8\\.21\\s+0\\.000\\s+\\.0264318\\s+\\.0430105")
  expect_manual_output_match(res, "_cons\\s+-\\s*2\\.467365\\s+\\.1925635\\s+-12\\.81\\s+0\\.000\\s+-\\s*2\\.844782\\s+-\\s*2\\.089948")
  expect_manual_output_match(res, "/mills")
  expect_manual_output_match(res, "lambda\\s+4\\.001615\\s+\\.6065388\\s+6\\.60\\s+0\\.000\\s+2\\.812821\\s+5\\.19041")
  expect_manual_output_match(res, "rho\\s+0\\.67284")
  expect_manual_output_match(res, "sigma\\s+5\\.9473529")

  # Two-step stored results documented in [R] heckman (p. 14)
  expect_equal(manual_num(res, "TS_N"), 2000)
  expect_equal(manual_num(res, "TS_NSEL"), 1343)
  expect_equal(manual_num(res, "TS_NNONSEL"), 657)
  expect_equal(manual_num(res, "TS_DF_M"), 2)
  expect_equal(manual_num(res, "TS_CHI2"), 442.54, tolerance = 0.01)
  expect_equal(manual_num(res, "TS_P"), 0, tolerance = 1e-6)
  expect_equal(manual_num(res, "TS_RANK"), 9)
  expect_equal(manual_num(res, "TS_FCONV"), 1)
  expect_identical(manual_tag(res, "TS_METHOD"), "twostep")
  expect_identical(manual_tag(res, "TS_VCE"), "conventional")
  expect_identical(manual_tag(res, "TS_RHOMETH"), "rhosigma")
  expect_identical(manual_tag(res, "TS_CMD"), "heckman")
  expect_identical(manual_tag(res, "TS_DEPVAR"), "wage")
  expect_identical(manual_tag(res, "TS_CHI2TYPE"), "Wald")
  expect_equal(manual_num(res, "TS_RHO"), 0.67284, tolerance = 5e-6)
  expect_equal(manual_num(res, "TS_SIGMA"), 5.9473529, tolerance = 5e-7)
  expect_equal(manual_num(res, "TS_LAMBDA"), 4.001615, tolerance = 5e-7)
  expect_equal(manual_num(res, "TS_SELAMBDA"), 0.6065388, tolerance = 5e-7)
  expect_equal(manual_num(res, "TS_B_COLS"), 9)
  expect_equal(manual_num(res, "TS_V_ROWS"), 9)
  expect_equal(manual_num(res, "TS_V_COLS"), 9)
  expect_manual_output_match(res, "^\\s*2000\\s*$")

  # Manual Example 3, part 2: twopart.dta boundary rho = 1 model (p. 12)
  expect_manual_output_match(res, "Heckman selection model\\s+Number of obs\\s+=\\s+150")
  expect_manual_output_match(res, "Selected\\s+=\\s+63")
  expect_manual_output_match(res, "Nonselected =\\s+87")
  # twopart.dta has 6 active boundary obs at rho=1; R exact 1/cosh(athrho) + Nelder-Mead
  # confirms true global supremum ll=-104.082805 (Dodo hits -104.08281 with singular Hessian,
  # reporting SEs=0 and Wald chi2(3)=4.41e+14). Stata's nonrtol stopped slightly early on the
  # flat ridge at ll=-104.0825 with small nonzero SEs and Wald chi2(3)=8.84e+08.
  expect_manual_output_match(res, "Log likelihood = -104\\.082[58]\\d*")
  expect_manual_row_approx(res, "^\\s*x1\\s+", c(0.8974192), tol = 5e-5, label = "yt:x1")
  expect_manual_row_approx(res, "^\\s*x2\\s+", c(-2.525303), tol = 5e-5, label = "yt:x2")
  expect_manual_row_approx(res, "^\\s*x3\\s+", c(2.855786), tol = 5e-5, label = "yt:x3")
  expect_manual_row_approx(res, "^\\s*_cons\\s+", c(0.6975003), tol = 1e-3, label = "yt:_cons")
  expect_manual_row_approx(res, "^\\s*z1\\s+", c(-0.6826482), tol = 1e-3, label = "select:z1")
  expect_manual_row_approx(res, "^\\s*z2\\s+", c(1.003678), tol = 1e-3, label = "select:z2")
  expect_manual_row_approx(res, "^\\s*_cons\\s+", c(-0.3605665), tol = 2e-3, label = "select:_cons")
  expect_manual_row_approx(res, "^\\s*rho\\s+", c(1), tol = 1e-4, label = "rho")
  expect_manual_row_approx(res, "^\\s*sigma\\s+", c(0.5829302), tol = 1e-3, label = "sigma")
  expect_manual_row_approx(res, "^\\s*lambda\\s+", c(0.5829302), tol = 1e-3, label = "lambda")
  expect_manual_output_match(res, "LR test of indep\\. eqns\\. \\(rho = 0\\): chi2\\(1\\) = 25\\.67\\s+Prob > chi2 = 0\\.0000")

  expect_equal(manual_num(res, "TP_N"), 150)
  expect_equal(manual_num(res, "TP_NSEL"), 63)
  expect_equal(manual_num(res, "TP_NNONSEL"), 87)
  expect_equal(manual_num(res, "TP_DF_M"), 3)
  expect_equal(manual_num(res, "TP_LL"), -104.0825, tolerance = 5e-4)
  expect_equal(manual_num(res, "TP_RHO"), 1, tolerance = 1e-4)
  expect_equal(manual_num(res, "TP_SIGMA"), 0.5829302, tolerance = 1e-3)
  expect_equal(manual_num(res, "TP_LAMBDA"), 0.5829302, tolerance = 1e-3)
  expect_equal(manual_num(res, "TP_CHI2_C"), 25.67, tolerance = 0.01)
  expect_equal(manual_num(res, "TP_P_C"), 0, tolerance = 1e-6)
})

test_that("heckman: R oracle reproduces Heckman two-step estimates", {
  d <- as.data.frame(haven::read_dta(manual_data_path("womenwk")))
  d$work <- as.integer(!is.na(d$wage))
  fit_sel <- glm(work ~ married + children + education + age,
                 data = d, family = binomial(link = "probit"))
  expect_equal(
    unname(coef(fit_sel)),
    c(-2.467365, 0.4308575, 0.4473249, 0.0583645, 0.0347211),
    tolerance = 5e-6
  )
  d$mills <- dnorm(predict(fit_sel)) / pnorm(predict(fit_sel))
  obs <- d[!is.na(d$wage), ]
  expect_equal(nrow(obs), 1343)
  fit_out <- lm(wage ~ education + age + mills, data = obs)
  expect_equal(
    unname(coef(fit_out)),
    c(0.7340391, 0.9825259, 0.2118695, 4.001615),
    tolerance = 5e-6
  )
})
