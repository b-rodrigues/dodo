# Stata 19 Survival Analysis Reference Manual — streg
# https://www.stata.com/manuals/ststreg.pdf
#
# Worked examples:
# - Example 1: Weibull PH regression (kva.dta)
# - Example 2: Replay with nohr (kva.dta)
# - Example 3: Weibull AFT regression via time option (kva.dta)
# - Example 4: Multiple-record/multiple-failure Weibull PH with vce(robust) (mfail3.dta)
# - Example 5: Exponential PH regression with vce(robust) (mfail3.dta)
# - Example 6: Generalized gamma + test [kappa]=1 + Table 2 model comparison/AIC (cancer.dta)
# - Example 7: Parameterizing ancillary parameter with ancillary(male) (hip3.dta)
# - Example 8: Stratified Weibull PH regression with strata(drug) (cancer.dta)
# - Example 9: Weibull PH with ancillary(i.drug) (cancer.dta)
# - Example 10: Unshared gamma & inverse-Gaussian frailty models (bc.dta)
# - Example 11: Shared inverse-Gaussian frailty — Weibull & lognormal (catheter.dta)
#
# Manual quirks noted:
# - Example 6: `cancer.dta` value label for `drug` maps 2 to `Other` and 3 to `NA`
#   (seen in Examples 8 and 9).
# - Example 10: in the full inverse-Gaussian frailty model with `dietfat`, theta
#   hits the boundary near 0 (6.17e-07), `/lntheta` SE is huge (2673.364), and
#   LR test chibar2(01) = 0.00 (Prob >= chibar2 = 1.000).

test_that("ST manual 032 streg: Examples 1-3 Weibull PH, nohr, and AFT (kva.dta)", {
  res <- run_manual_example(
    c(
      'use "kva.dta", clear',
      'stset failtime',
      'display "EX1_BEGIN"',
      'streg load bearings, distribution(weibull)',
      'display "EX2_BEGIN"',
      'streg, nohr',
      'display "EX3_BEGIN"',
      'streg load bearings, distribution(weibull) time nolog'
    ),
    data = "kva"
  )

  expect_identical(res$status, 0L, info = res$output)

  ex1 <- manual_section(res, "EX1_BEGIN", "EX2_BEGIN")
  expect_manual_output_match(ex1, "Weibull PH regression")
  expect_manual_row_approx(ex1, "No\\. of subjects\\s*=", 12, tol = 0, label = "ex1 subj")
  expect_manual_row_approx(ex1, "No\\. of failures\\s*=", 12, tol = 0, label = "ex1 fail")
  expect_manual_row_approx(ex1, "Time at risk\\s*=", 896, tol = 0, label = "ex1 risk")
  expect_manual_row_approx(ex1, "LR chi2\\(2\\)\\s*=", 30.27, tol = 0.05, label = "ex1 LR chi2")
  expect_manual_row_approx(ex1, "Log likelihood\\s*=", 5.6934189, tol = 1e-3, label = "ex1 ll")
  expect_manual_row_approx(ex1, "^\\s*load\\s+", c(1.599315, 0.1883807, 3.99, 0.000, 1.269616, 2.014631), tol = 1e-3, label = "ex1 load HR")
  expect_manual_row_approx(ex1, "^\\s*bearings\\s+", c(0.1887995, 0.1312109, -2.40, 0.016, 0.0483546, 0.7371644), tol = 1e-3, label = "ex1 bearings HR")
  expect_manual_row_approx(ex1, "^\\s*_cons\\s+", c(2.51e-20, 2.66e-19, -4.26, 0.000), tol = 1e-18, rel_tol = 5e-2, label = "ex1 _cons HR")
  expect_manual_row_approx(ex1, "^\\s*/ln_p\\s+", c(2.051552, 0.2317074, 8.85, 0.000, 1.597414, 2.505691), tol = 1e-3, label = "ex1 ln_p")
  expect_manual_row_approx(ex1, "^\\s*p\\s+", c(7.779969, 1.802677, 4.940241, 12.25202), tol = 5e-3, label = "ex1 p")
  expect_manual_row_approx(ex1, "^\\s*1/p\\s+", c(0.1285352, 0.0297826, 0.0816192, 0.2024193), tol = 1e-3, label = "ex1 1/p")

  ex2 <- manual_section(res, "EX2_BEGIN", "EX3_BEGIN")
  expect_manual_row_approx(ex2, "LR chi2\\(2\\)\\s*=", 30.27, tol = 0.05, label = "ex2 LR chi2")
  expect_manual_row_approx(ex2, "Log likelihood\\s*=", 5.6934189, tol = 1e-3, label = "ex2 ll")
  expect_manual_row_approx(ex2, "^\\s*load\\s+", c(0.4695753, 0.1177884, 3.99, 0.000, 0.2387143, 0.7004363), tol = 1e-3, label = "ex2 load")
  expect_manual_row_approx(ex2, "^\\s*bearings\\s+", c(-1.667069, 0.6949745, -2.40, 0.016, -3.029194, -0.3049443), tol = 2e-3, label = "ex2 bearings")
  expect_manual_row_approx(ex2, "^\\s*_cons\\s+", c(-45.13191, 10.60663, -4.26, 0.000, -65.92053, -24.34329), tol = 2e-2, label = "ex2 _cons")
  expect_manual_row_approx(ex2, "^\\s*/ln_p\\s+", c(2.051552, 0.2317074, 8.85, 0.000, 1.597414, 2.505691), tol = 1e-3, label = "ex2 ln_p")

  ex3 <- manual_section(res, "EX3_BEGIN")
  expect_manual_output_match(ex3, "Weibull AFT regression")
  expect_manual_row_approx(ex3, "LR chi2\\(2\\)\\s*=", 30.27, tol = 0.05, label = "ex3 LR chi2")
  expect_manual_row_approx(ex3, "Log likelihood\\s*=", 5.6934189, tol = 1e-3, label = "ex3 ll")
  expect_manual_row_approx(ex3, "^\\s*load\\s+", c(-0.060357, 0.0062214, -9.70, 0.000, -0.0725507, -0.0481632), tol = 1e-3, label = "ex3 load")
  expect_manual_row_approx(ex3, "^\\s*bearings\\s+", c(0.2142771, 0.0746451, 2.87, 0.004, 0.0679753, 0.3605789), tol = 1e-3, label = "ex3 bearings")
  expect_manual_row_approx(ex3, "^\\s*_cons\\s+", c(5.80104, 0.1752301, 33.11, 0.000, 5.457595, 6.144485), tol = 2e-3, label = "ex3 _cons")
  expect_manual_row_approx(ex3, "^\\s*/ln_p\\s+", c(2.051552, 0.2317074, 8.85, 0.000, 1.597414, 2.505691), tol = 1e-3, label = "ex3 ln_p")
})

test_that("ST manual 032 streg: Examples 4 and 5 multiple-failure Weibull and exponential (mfail3.dta)", {
  res <- run_manual_example(
    c(
      'use "mfail3.dta", clear',
      'display "EX4_DESC_BEGIN"',
      'stdescribe',
      'display "EX4_WB_BEGIN"',
      'streg x1 x2, distribution(weibull) vce(robust)',
      'display "EX5_EXP_BEGIN"',
      'streg x1 x2, distribution(exp) vce(robust)'
    ),
    data = "mfail3"
  )

  expect_identical(res$status, 0L, info = res$output)

  desc <- manual_section(res, "EX4_DESC_BEGIN", "EX4_WB_BEGIN")
  expect_manual_row_approx(desc, "Number of subjects\\s+", 926, tol = 0, label = "ex4 subj")
  expect_manual_row_approx(desc, "Number of records\\s+", c(1734, 1.87257, 1, 2, 4), tol = 1e-3, label = "ex4 rec")
  expect_manual_row_approx(desc, "Subjects with gap\\s+", 6, tol = 0, label = "ex4 gaps")
  expect_manual_row_approx(desc, "Time on gap\\s+", c(411, 68.5, 16, 57.5, 133), tol = 1e-2, label = "ex4 gap time")
  expect_manual_row_approx(desc, "Time at risk\\s+", c(435444, 470.2419, 1, 477, 960), tol = 1e-2, label = "ex4 risk")
  expect_manual_row_approx(desc, "Failures\\s+", c(808, 0.8725702, 0, 1, 3), tol = 1e-3, label = "ex4 fail")

  wb <- manual_section(res, "EX4_WB_BEGIN", "EX5_EXP_BEGIN")
  expect_manual_output_match(wb, "Weibull PH regression")
  expect_manual_row_approx(wb, "No\\. of subjects\\s*=", 926, tol = 0, label = "ex4 wb subj")
  expect_manual_row_approx(wb, "Number of obs\\s*=", 1734, tol = 0, label = "ex4 wb N")
  expect_manual_row_approx(wb, "No\\. of failures\\s*=", 808, tol = 0, label = "ex4 wb fail")
  expect_manual_row_approx(wb, "Time at risk\\s*=", 435444, tol = 0.5, label = "ex4 wb risk")
  expect_manual_row_approx(wb, "Wald chi2\\(2\\)\\s*=", 154.45, tol = 0.2, label = "ex4 wb Wald")
  expect_manual_row_approx(wb, "Log pseudolikelihood\\s*=", -1326.4449, tol = 1e-2, label = "ex4 wb ll")
  expect_manual_output_match(wb, "Std\\. err\\. adjusted for 926 clusters in id")
  expect_manual_row_approx(wb, "^\\s*x1\\s+", c(2.240069, 0.1812848, 9.97, 0.000, 1.911504, 2.625111), tol = 2e-3, label = "ex4 wb x1")
  expect_manual_row_approx(wb, "^\\s*x2\\s+", c(0.3206515, 0.0504626, -7.23, 0.000, 0.2355458, 0.436507), tol = 1e-3, label = "ex4 wb x2")
  expect_manual_row_approx(wb, "^\\s*_cons\\s+", c(0.0006962, 0.0001792, -28.25, 0.000, 0.0004204, 0.001153), tol = 1e-4, label = "ex4 wb _cons")
  expect_manual_row_approx(wb, "^\\s*/ln_p\\s+", c(0.1771265, 0.0310111, 5.71, 0.000, 0.1163458, 0.2379071), tol = 1e-3, label = "ex4 wb ln_p")
  expect_manual_row_approx(wb, "^\\s*p\\s+", c(1.193782, 0.0370205, 1.123384, 1.268591), tol = 1e-3, label = "ex4 wb p")
  expect_manual_row_approx(wb, "^\\s*1/p\\s+", c(0.8376738, 0.0259772, 0.7882759, 0.8901674), tol = 1e-3, label = "ex4 wb 1/p")

  ex5 <- manual_section(res, "EX5_EXP_BEGIN")
  expect_manual_output_match(ex5, "Exponential PH regression")
  expect_manual_row_approx(ex5, "Wald chi2\\(2\\)\\s*=", 166.92, tol = 0.2, label = "ex5 exp Wald")
  expect_manual_row_approx(ex5, "Log pseudolikelihood\\s*=", -1341.5893, tol = 1e-2, label = "ex5 exp ll")
  expect_manual_output_match(ex5, "Std\\. err\\. adjusted for 926 clusters in id")
  expect_manual_row_approx(ex5, "^\\s*x1\\s+", c(2.19065, 0.1684399, 10.20, 0.000, 1.884186, 2.54696), tol = 2e-3, label = "ex5 exp x1")
  expect_manual_row_approx(ex5, "^\\s*x2\\s+", c(0.3037259, 0.0462489, -7.83, 0.000, 0.2253552, 0.4093511), tol = 1e-3, label = "ex5 exp x2")
  expect_manual_row_approx(ex5, "^\\s*_cons\\s+", c(0.0024536, 0.0001535, -96.05, 0.000, 0.0021704, 0.0027738), tol = 1e-4, label = "ex5 exp _cons")
})

test_that("ST manual 032 streg: Example 6 generalized gamma and Table 2 comparison (cancer.dta)", {
  res <- run_manual_example(
    c(
      'use "cancer.dta", clear',
      'stset studytime, failure(died)',
      'replace drug = drug==2 | drug==3',
      'display "EX6_GG_BEGIN"',
      'streg drug age, distribution(ggamma) nolog',
      'display "EX6_TEST_BEGIN"',
      'test [kappa] = 1',
      'display "EX6_IC_GG_BEGIN"',
      'estat ic',
      'display "EX6_EXP_BEGIN"',
      'streg drug age, distribution(exp) time nolog',
      'estat ic',
      'display "EX6_WB_BEGIN"',
      'streg drug age, distribution(weibull) time nolog',
      'estat ic',
      'display "EX6_LN_BEGIN"',
      'streg drug age, distribution(lnormal) nolog',
      'estat ic',
      'display "EX6_LL_BEGIN"',
      'streg drug age, distribution(llogistic) nolog',
      'estat ic'
    ),
    data = "cancer"
  )

  expect_identical(res$status, 0L, info = res$output)

  gg <- manual_section(res, "EX6_GG_BEGIN", "EX6_TEST_BEGIN")
  expect_manual_output_match(gg, "Generalized gamma AFT regression")
  expect_manual_row_approx(gg, "No\\. of subjects\\s*=", 48, tol = 0, label = "ex6 gg subj")
  expect_manual_row_approx(gg, "No\\. of failures\\s*=", 31, tol = 0, label = "ex6 gg fail")
  expect_manual_row_approx(gg, "Time at risk\\s*=", 744, tol = 0, label = "ex6 gg risk")
  expect_manual_row_approx(gg, "LR chi2\\(2\\)\\s*=", 36.07, tol = 0.05, label = "ex6 gg LR chi2")
  expect_manual_row_approx(gg, "Log likelihood\\s*=", -42.452006, tol = 1e-3, label = "ex6 gg ll")
  expect_manual_row_approx(gg, "^\\s*drug\\s+", c(1.394658, 0.2557198, 5.45, 0.000, 0.893456, 1.895859), tol = 2e-3, label = "ex6 gg drug")
  expect_manual_row_approx(gg, "^\\s*age\\s+", c(-0.0780416, 0.0227978, -3.42, 0.001, -0.1227245, -0.0333587), tol = 1e-3, label = "ex6 gg age")
  expect_manual_row_approx(gg, "^\\s*_cons\\s+", c(6.456091, 1.238457, 5.21, 0.000, 4.02876, 8.883421), tol = 5e-3, label = "ex6 gg _cons")
  expect_manual_row_approx(gg, "^\\s*/lnsigma\\s+", c(-0.3793632, 0.183707, -2.07, 0.039, -0.7394222, -0.0193041), tol = 2e-3, label = "ex6 gg lnsigma")
  expect_manual_row_approx(gg, "^\\s*/kappa\\s+", c(0.4669252, 0.5419478, 0.86, 0.389, -0.595273, 1.529123), tol = 5e-3, label = "ex6 gg kappa")
  expect_manual_row_approx(gg, "^\\s*sigma\\s+", c(0.684297, 0.1257101, 0.4773897, 0.980881), tol = 2e-3, label = "ex6 gg sigma")

  tst <- manual_section(res, "EX6_TEST_BEGIN", "EX6_IC_GG_BEGIN")
  expect_manual_row_approx(tst, "chi2\\(\\s*1\\)\\s*=", 0.97, tol = 0.02, label = "ex6 kappa=1 chi2")
  expect_manual_row_approx(tst, "Prob > chi2\\s*=", 0.3253, tol = 2e-3, label = "ex6 kappa=1 p")

  ic_gg <- manual_section(res, "EX6_IC_GG_BEGIN", "EX6_EXP_BEGIN")
  expect_manual_row_approx(ic_gg, "^\\s*\\.\\s+48\\s+-?\\d+\\.?\\d*\\s+", c(-42.452006, 5, 94.90401), tol = 1e-2, label = "ex6 gg AIC")

  ex <- manual_section(res, "EX6_EXP_BEGIN", "EX6_WB_BEGIN")
  expect_manual_row_approx(ex, "Log likelihood\\s*=", -48.397094, tol = 1e-3, label = "ex6 exp ll")
  expect_manual_row_approx(ex, "^\\s*drug\\s+", 1.682625, tol = 2e-3, label = "ex6 exp drug")
  expect_manual_row_approx(ex, "^\\s*age\\s+", -0.0886715, tol = 1e-3, label = "ex6 exp age")
  expect_manual_row_approx(ex, "^\\s*_cons\\s+", 7.146218, tol = 5e-3, label = "ex6 exp _cons")
  expect_manual_row_approx(ex, "^\\s*\\.\\s+48\\s+-?\\d+\\.?\\d*\\s+", c(-48.397094, 3, 102.7942), tol = 1e-2, label = "ex6 exp AIC")

  wb <- manual_section(res, "EX6_WB_BEGIN", "EX6_LN_BEGIN")
  expect_manual_row_approx(wb, "Log likelihood\\s*=", -42.931335, tol = 1e-3, label = "ex6 wb ll")
  expect_manual_row_approx(wb, "^\\s*drug\\s+", 1.305563, tol = 2e-3, label = "ex6 wb drug")
  expect_manual_row_approx(wb, "^\\s*age\\s+", -0.0714323, tol = 1e-3, label = "ex6 wb age")
  expect_manual_row_approx(wb, "^\\s*_cons\\s+", 6.289679, tol = 5e-3, label = "ex6 wb _cons")
  expect_manual_row_approx(wb, "^\\s*p\\s+", 1.682751, tol = 2e-3, label = "ex6 wb p")
  expect_manual_row_approx(wb, "^\\s*\\.\\s+48\\s+-?\\d+\\.?\\d*\\s+", c(-42.931335, 4, 93.86267), tol = 1e-2, label = "ex6 wb AIC")

  ln <- manual_section(res, "EX6_LN_BEGIN", "EX6_LL_BEGIN")
  expect_manual_row_approx(ln, "Log likelihood\\s*=", -42.800864, tol = 1e-3, label = "ex6 ln ll")
  expect_manual_row_approx(ln, "^\\s*drug\\s+", 1.445838, tol = 2e-3, label = "ex6 ln drug")
  expect_manual_row_approx(ln, "^\\s*age\\s+", -0.0833996, tol = 1e-3, label = "ex6 ln age")
  expect_manual_row_approx(ln, "^\\s*_cons\\s+", 6.580887, tol = 5e-3, label = "ex6 ln _cons")
  expect_manual_row_approx(ln, "^\\s*sigma\\s+", 0.751136, tol = 1e-3, label = "ex6 ln sigma")
  expect_manual_row_approx(ln, "^\\s*\\.\\s+48\\s+-?\\d+\\.?\\d*\\s+", c(-42.800864, 4, 93.60173), tol = 1e-2, label = "ex6 ln AIC")

  ll <- manual_section(res, "EX6_LL_BEGIN")
  expect_manual_row_approx(ll, "Log likelihood\\s*=", -43.21698, tol = 1e-3, label = "ex6 ll ll")
  expect_manual_row_approx(ll, "^\\s*drug\\s+", 1.420237, tol = 2e-3, label = "ex6 ll drug")
  expect_manual_row_approx(ll, "^\\s*age\\s+", -0.0803289, tol = 1e-3, label = "ex6 ll age")
  expect_manual_row_approx(ll, "^\\s*_cons\\s+", 6.446711, tol = 5e-3, label = "ex6 ll _cons")
  expect_manual_row_approx(ll, "^\\s*gamma\\s+", 0.429276, tol = 1e-3, label = "ex6 ll gamma")
  expect_manual_row_approx(ll, "^\\s*\\.\\s+48\\s+-?\\d+\\.?\\d*\\s+", c(-43.21698, 4, 94.43396), tol = 1e-2, label = "ex6 ll AIC")
})

test_that("ST manual 032 streg: Example 7 ancillary parameterization (hip3.dta)", {
  res <- run_manual_example(
    c(
      'use "hip3.dta", clear',
      'display "EX7_BEGIN"',
      'streg protect age, distribution(weibull) ancillary(male) nolog'
    ),
    data = "hip3"
  )

  expect_identical(res$status, 0L, info = res$output)

  ex7 <- manual_section(res, "EX7_BEGIN")
  expect_manual_output_match(ex7, "Weibull PH regression")
  expect_manual_row_approx(ex7, "No\\. of subjects\\s*=", 148, tol = 0, label = "ex7 subj")
  expect_manual_row_approx(ex7, "Number of obs\\s*=", 206, tol = 0, label = "ex7 N")
  expect_manual_row_approx(ex7, "No\\. of failures\\s*=", 37, tol = 0, label = "ex7 fail")
  expect_manual_row_approx(ex7, "Time at risk\\s*=", 1703, tol = 0, label = "ex7 risk")
  expect_manual_row_approx(ex7, "LR chi2\\(2\\)\\s*=", 39.80, tol = 0.05, label = "ex7 LR chi2")
  expect_manual_row_approx(ex7, "Log likelihood\\s*=", -69.323532, tol = 1e-3, label = "ex7 ll")
  expect_manual_row_approx(ex7, "^\\s*protect\\s+", c(-2.130058, 0.3567005, -5.97, 0.000, -2.829178, -1.430938), tol = 2e-3, label = "ex7 protect")
  expect_manual_row_approx(ex7, "^\\s*age\\s+", c(0.0939131, 0.0341107, 2.75, 0.006, 0.0270573, 0.1607689), tol = 1e-3, label = "ex7 age")
  expect_manual_row_approx(ex7, "^\\s*_cons\\s+", c(-10.17575, 2.551821, -3.99, 0.000, -15.17722, -5.174269), occurrence = 1L, tol = 1e-2, label = "ex7 _t _cons")
  expect_manual_row_approx(ex7, "^\\s*male\\s+", c(-0.4887189, 0.185608, -2.63, 0.008, -0.8525039, -0.1249339), tol = 1e-3, label = "ex7 ln_p male")
  expect_manual_row_approx(ex7, "^\\s*_cons\\s+", c(0.4540139, 0.1157915, 3.92, 0.000, 0.2270667, 0.6809611), occurrence = 2L, tol = 1e-3, label = "ex7 ln_p _cons")
})

test_that("ST manual 032 streg: Examples 8 and 9 strata() and ancillary(i.drug) (cancer.dta)", {
  res <- run_manual_example(
    c(
      'use "cancer.dta", clear',
      'stset studytime, failure(died)',
      'display "EX8_BEGIN"',
      'streg age, distribution(weibull) strata(drug) nolog',
      'display "EX9_BEGIN"',
      'streg age, distribution(weibull) ancillary(i.drug) nolog'
    ),
    data = "cancer"
  )

  expect_identical(res$status, 0L, info = res$output)

  ex8 <- manual_section(res, "EX8_BEGIN", "EX9_BEGIN")
  expect_manual_output_match(ex8, "Strata variable: drug")
  expect_manual_row_approx(ex8, "LR chi2\\(3\\)\\s*=", 16.58, tol = 0.05, label = "ex8 LR chi2")
  expect_manual_row_approx(ex8, "Log likelihood\\s*=", -41.113074, tol = 1e-3, label = "ex8 ll")
  expect_manual_row_approx(ex8, "Prob > chi2\\s*=", 0.0009, tol = 1e-3, label = "ex8 p")
  expect_manual_row_approx(ex8, "^\\s*age\\s+", c(0.1212332, 0.0367538, 3.30, 0.001, 0.049197, 0.1932694), tol = 1e-3, label = "ex8 age")
  expect_manual_row_approx(ex8, "^\\s*Other\\s+", c(-4.561178, 2.339448, -1.95, 0.051, -9.146411, 0.0240556), occurrence = 1L, tol = 5e-3, label = "ex8 _t Other")
  expect_manual_row_approx(ex8, "^\\s*NA\\s+", c(-3.715737, 2.595986, -1.43, 0.152, -8.803776, 1.372302), occurrence = 1L, tol = 5e-3, label = "ex8 _t NA")
  expect_manual_row_approx(ex8, "^\\s*_cons\\s+", c(-10.36921, 2.341022, -4.43, 0.000, -14.95753, -5.780896), occurrence = 1L, tol = 1e-2, label = "ex8 _t _cons")
  expect_manual_row_approx(ex8, "^\\s*Other\\s+", c(0.4872195, 0.332019, 1.47, 0.142, -0.1635257, 1.137965), occurrence = 2L, tol = 2e-3, label = "ex8 ln_p Other")
  expect_manual_row_approx(ex8, "^\\s*NA\\s+", c(0.2194213, 0.4079989, 0.54, 0.591, -0.5802418, 1.019084), occurrence = 2L, tol = 2e-3, label = "ex8 ln_p NA")
  expect_manual_row_approx(ex8, "^\\s*_cons\\s+", c(0.4541282, 0.1715663, 2.65, 0.008, 0.1178645, 0.7903919), occurrence = 2L, tol = 1e-3, label = "ex8 ln_p _cons")

  ex9 <- manual_section(res, "EX9_BEGIN")
  expect_manual_row_approx(ex9, "LR chi2\\(1\\)\\s*=", 9.61, tol = 0.05, label = "ex9 LR chi2")
  expect_manual_row_approx(ex9, "Log likelihood\\s*=", -44.596379, tol = 1e-3, label = "ex9 ll")
  expect_manual_row_approx(ex9, "Prob > chi2\\s*=", 0.0019, tol = 1e-3, label = "ex9 p")
  expect_manual_row_approx(ex9, "^\\s*age\\s+", c(0.1126419, 0.0362786, 3.10, 0.002, 0.0415373, 0.1837466), tol = 1e-3, label = "ex9 age")
  expect_manual_row_approx(ex9, "^\\s*_cons\\s+", c(-10.95772, 2.308489, -4.75, 0.000, -15.48227, -6.433162), occurrence = 1L, tol = 1e-2, label = "ex9 _t _cons")
  expect_manual_row_approx(ex9, "^\\s*Other\\s+", c(-0.3279568, 0.11238, -2.92, 0.004, -0.5482176, -0.107696), tol = 1e-3, label = "ex9 ln_p Other")
  expect_manual_row_approx(ex9, "^\\s*NA\\s+", c(-0.4775351, 0.1091141, -4.38, 0.000, -0.6913948, -0.2636755), tol = 1e-3, label = "ex9 ln_p NA")
  expect_manual_row_approx(ex9, "^\\s*_cons\\s+", c(0.6684086, 0.1327284, 5.04, 0.000, 0.4082657, 0.9285514), occurrence = 2L, tol = 1e-3, label = "ex9 ln_p _cons")
})

test_that("ST manual 032 streg: Example 10 unshared frailty models (bc.dta)", {
  res <- run_manual_example(
    c(
      'use "bc.dta", clear',
      'list in 1/12',
      'stset t, fail(dead)',
      'display "EX10_GAMMA_BEGIN"',
      'streg age smoking, distribution(weibull) frailty(gamma)',
      'display "EX10_IG_BEGIN"',
      'streg age smoking, distribution(weibull) frailty(invgauss) nolog',
      'display "EX10_IG_FULL_BEGIN"',
      'streg age smoking dietfat, distribution(weibull) frailty(invgauss) nolog'
    ),
    data = "bc"
  )

  expect_identical(res$status, 0L, info = res$output)

  gm <- manual_section(res, "EX10_GAMMA_BEGIN", "EX10_IG_BEGIN")
  expect_manual_output_match(gm, "Gamma frailty")
  expect_manual_row_approx(gm, "No\\. of subjects\\s*=", 80, tol = 0, label = "ex10 gm subj")
  expect_manual_row_approx(gm, "No\\. of failures\\s*=", 58, tol = 0, label = "ex10 gm fail")
  expect_manual_row_approx(gm, "Time at risk\\s*=", 1257.07, tol = 0.05, label = "ex10 gm risk")
  expect_manual_row_approx(gm, "LR chi2\\(2\\)\\s*=", 135.75, tol = 0.2, label = "ex10 gm LR chi2")
  expect_manual_row_approx(gm, "Log likelihood\\s*=", -68.135804, tol = 5e-3, label = "ex10 gm ll")
  expect_manual_row_approx(gm, "^\\s*age\\s+", c(1.475948, 0.1379987, 4.16, 0.000, 1.228811, 1.772788), tol = 2e-3, label = "ex10 gm age")
  expect_manual_row_approx(gm, "^\\s*smoking\\s+", c(2.788548, 1.457031, 1.96, 0.050, 1.00143, 7.764894), tol = 5e-3, label = "ex10 gm smoking")
  expect_manual_row_approx(gm, "^\\s*/ln_p\\s+", c(1.087761, 0.222261, 4.89, 0.000, 0.6521376, 1.523385), tol = 2e-3, label = "ex10 gm ln_p")
  expect_manual_row_approx(gm, "^\\s*/lntheta\\s+", c(0.3307466, 0.5250758, 0.63, 0.529, -0.698383, 1.359876), tol = 5e-3, label = "ex10 gm lntheta")
  expect_manual_row_approx(gm, "^\\s*p\\s+", c(2.967622, 0.6595867, 1.91964, 4.587727), tol = 5e-3, label = "ex10 gm p")
  expect_manual_row_approx(gm, "^\\s*theta\\s+", c(1.392007, 0.7309092, 0.4973889, 3.895711), tol = 5e-3, label = "ex10 gm theta")
  expect_manual_row_approx(gm, "chibar2\\(01\\)\\s*=", 22.57, tol = 0.05, label = "ex10 gm chibar2")

  ig <- manual_section(res, "EX10_IG_BEGIN", "EX10_IG_FULL_BEGIN")
  expect_manual_output_match(ig, "Inverse-Gaussian frailty")
  expect_manual_row_approx(ig, "LR chi2\\(2\\)\\s*=", 125.44, tol = 0.2, label = "ex10 ig LR chi2")
  expect_manual_row_approx(ig, "Log likelihood\\s*=", -73.838578, tol = 5e-3, label = "ex10 ig ll")
  expect_manual_row_approx(ig, "^\\s*age\\s+", c(1.284133, 0.0463256, 6.93, 0.000, 1.196473, 1.378217), tol = 2e-3, label = "ex10 ig age")
  expect_manual_row_approx(ig, "^\\s*smoking\\s+", c(2.905409, 1.252785, 2.47, 0.013, 1.247892, 6.764528), tol = 5e-3, label = "ex10 ig smoking")
  expect_manual_row_approx(ig, "^\\s*/ln_p\\s+", c(0.7173904, 0.1434382, 5.00, 0.000, 0.4362567, 0.9985241), tol = 2e-3, label = "ex10 ig ln_p")
  expect_manual_row_approx(ig, "^\\s*/lntheta\\s+", c(0.2374778, 0.8568064, 0.28, 0.782, -1.441832, 1.916788), tol = 5e-3, label = "ex10 ig lntheta")
  expect_manual_row_approx(ig, "^\\s*theta\\s+", c(1.268047, 1.086471, 0.2364941, 6.799082), tol = 5e-3, label = "ex10 ig theta")
  expect_manual_row_approx(ig, "chibar2\\(01\\)\\s*=", 11.16, tol = 0.05, label = "ex10 ig chibar2")

  full <- manual_section(res, "EX10_IG_FULL_BEGIN")
  expect_manual_row_approx(full, "LR chi2\\(3\\)\\s*=", 246.41, tol = 0.2, label = "ex10 full LR chi2")
  expect_manual_row_approx(full, "Log likelihood\\s*=", -13.352142, tol = 5e-3, label = "ex10 full ll")
  expect_manual_row_approx(full, "^\\s*age\\s+", c(1.74928, 0.0985246, 9.93, 0.000, 1.566453, 1.953447), tol = 2e-3, label = "ex10 full age")
  expect_manual_row_approx(full, "^\\s*smoking\\s+", c(5.203552, 1.704943, 5.03, 0.000, 2.737814, 9.889992), tol = 5e-3, label = "ex10 full smoking")
  expect_manual_row_approx(full, "^\\s*dietfat\\s+", c(9.229842, 2.219331, 9.24, 0.000, 5.761312, 14.78656), tol = 1e-2, label = "ex10 full dietfat")
  expect_manual_row_approx(full, "^\\s*/ln_p\\s+", c(1.431742, 0.0978847, 14.63, 0.000, 1.239892, 1.623593), tol = 2e-3, label = "ex10 full ln_p")
  expect_manual_row_approx(full, "^\\s*p\\s+", c(4.185987, 0.4097439, 3.45524, 5.071278), tol = 5e-3, label = "ex10 full p")
  expect_manual_row_approx(full, "chibar2\\(01\\)\\s*=", 0.00, tol = 0.02, label = "ex10 full chibar2")
  expect_manual_row_approx(full, "Prob >= chibar2\\s*=", 1.000, tol = 1e-2, label = "ex10 full p chibar2")
})

test_that("ST manual 032 streg: Example 11 shared inverse-Gaussian frailty (catheter.dta)", {
  res <- run_manual_example(
    c(
      'use "catheter.dta", clear',
      'stset time, fail(infect)',
      'display "EX11_WB_BEGIN"',
      'streg age female, distribution(weibull) frailty(invgauss) shared(patient) nolog',
      'display "EX11_LN_BEGIN"',
      'streg age female, distribution(lnormal) frailty(invgauss) shared(patient) nolog'
    ),
    data = "catheter"
  )

  expect_identical(res$status, 0L, info = res$output)

  wb <- manual_section(res, "EX11_WB_BEGIN", "EX11_LN_BEGIN")
  expect_manual_output_match(wb, "Inverse-Gaussian shared frailty")
  expect_manual_row_approx(wb, "Number of obs\\s*=", 76, tol = 0, label = "ex11 wb N")
  expect_manual_row_approx(wb, "Number of groups\\s*=", 38, tol = 0, label = "ex11 wb groups")
  expect_manual_row_approx(wb, "No\\. of failures\\s*=", 58, tol = 0, label = "ex11 wb fail")
  expect_manual_row_approx(wb, "Time at risk\\s*=", 7424, tol = 0.5, label = "ex11 wb risk")
  expect_manual_row_approx(wb, "LR chi2\\(2\\)\\s*=", 9.84, tol = 0.05, label = "ex11 wb LR chi2")
  expect_manual_row_approx(wb, "Log likelihood\\s*=", -99.093527, tol = 5e-3, label = "ex11 wb ll")
  expect_manual_row_approx(wb, "^\\s*age\\s+", c(1.006918, 0.013574, 0.51, 0.609, 0.9806623, 1.033878), tol = 1e-3, label = "ex11 wb age")
  expect_manual_row_approx(wb, "^\\s*female\\s+", c(0.2331376, 0.1046382, -3.24, 0.001, 0.0967322, 0.5618928), tol = 2e-3, label = "ex11 wb female")
  expect_manual_row_approx(wb, "^\\s*_cons\\s+", c(0.0110089, 0.0099266, -5.00, 0.000, 0.0018803, 0.0644557), tol = 1e-3, label = "ex11 wb _cons")
  expect_manual_row_approx(wb, "^\\s*/ln_p\\s+", c(0.1900625, 0.1315342, 1.44, 0.148, -0.0677398, 0.4478649), tol = 2e-3, label = "ex11 wb ln_p")
  expect_manual_row_approx(wb, "^\\s*/lntheta\\s+", c(0.0357272, 0.7745362, 0.05, 0.963, -1.482336, 1.55379), tol = 5e-3, label = "ex11 wb lntheta")
  expect_manual_row_approx(wb, "^\\s*p\\s+", c(1.209325, 0.1590676, 0.9345036, 1.564967), tol = 2e-3, label = "ex11 wb p")
  expect_manual_row_approx(wb, "^\\s*theta\\s+", c(1.036373, 0.8027085, 0.2271066, 4.729362), tol = 5e-3, label = "ex11 wb theta")
  expect_manual_row_approx(wb, "chibar2\\(01\\)\\s*=", 8.70, tol = 0.05, label = "ex11 wb chibar2")
  expect_manual_row_approx(wb, "Prob >= chibar2\\s*=", 0.002, tol = 2e-3, label = "ex11 wb p chibar2")

  ln <- manual_section(res, "EX11_LN_BEGIN")
  expect_manual_output_match(ln, "Lognormal AFT regression")
  expect_manual_output_match(ln, "Inverse-Gaussian shared frailty")
  expect_manual_row_approx(ln, "LR chi2\\(2\\)\\s*=", 16.34, tol = 0.05, label = "ex11 ln LR chi2")
  expect_manual_row_approx(ln, "Log likelihood\\s*=", -97.614583, tol = 5e-3, label = "ex11 ln ll")
  expect_manual_row_approx(ln, "^\\s*age\\s+", c(-0.0066762, 0.0099457, -0.67, 0.502, -0.0261694, 0.0128171), tol = 1e-3, label = "ex11 ln age")
  expect_manual_row_approx(ln, "^\\s*female\\s+", c(1.401719, 0.3334931, 4.20, 0.000, 0.7480844, 2.055354), tol = 3e-3, label = "ex11 ln female")
  expect_manual_row_approx(ln, "^\\s*_cons\\s+", c(3.336709, 0.4972641, 6.71, 0.000, 2.362089, 4.311329), tol = 5e-3, label = "ex11 ln _cons")
  expect_manual_row_approx(ln, "^\\s*/lnsigma\\s+", c(0.0625872, 0.1256185, 0.50, 0.618, -0.1836205, 0.3087949), tol = 2e-3, label = "ex11 ln lnsigma")
  expect_manual_row_approx(ln, "^\\s*/lntheta\\s+", c(-1.606248, 1.190775, -1.35, 0.177, -3.940125, 0.7276282), tol = 1e-2, label = "ex11 ln lntheta")
  expect_manual_row_approx(ln, "^\\s*sigma\\s+", c(1.064587, 0.1337318, 0.8322516, 1.361783), tol = 2e-3, label = "ex11 ln sigma")
  expect_manual_row_approx(ln, "^\\s*theta\\s+", c(0.2006389, 0.2389159, 0.0194458, 2.070165), tol = 5e-3, label = "ex11 ln theta")
  expect_manual_row_approx(ln, "chibar2\\(01\\)\\s*=", 1.53, tol = 0.05, label = "ex11 ln chibar2")
  expect_manual_row_approx(ln, "Prob >= chibar2\\s*=", 0.108, tol = 5e-3, label = "ex11 ln p chibar2")
})
