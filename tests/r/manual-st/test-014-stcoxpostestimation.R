# Stata 19 Survival Analysis Reference Manual — stcox postestimation
# https://www.stata.com/manuals/ststcoxpostestimation.pdf
#
# Worked examples:
# - Example 1: Baseline survivor function + null vs sts generate (stan3.dta)
# - Example 2: Baseline cumulative hazard (stan3.dta)
# - Example 3: Baseline hazard contributions + manual reconstruction (stan3.dta)
# - Making baseline reasonable: uncentered vs centered baseline (stan3.dta)
# - Example 4: Cox-Snell residuals + estat gofplot (drugtr.dta)
# - Example 5: Martingale residuals + lowess (drugtr.dta)
# - Example 6: Deviance residuals vs martingale residuals (drugtr.dta)
# - Example 7: DFBETAs (drugtr.dta)
# - Example 8: Likelihood displacement and LMAX values (drugtr.dta)
# - Example 9: Multiple records per subject ldisplace & partial (stan3.dta)
# - Predictions after stcox with tvc() option: r(198) + stsplit workaround (drugtr.dta)
# - Example 10: Shared frailty log frailties (catheter.dta)
# - Example 11: Harrell's C concordance statistic (drugtr.dta)
# - Example 12: Gonen and Heller's K concordance statistic (drugtr.dta)
#
# Manual quirks noted:
# - `estat phtest` is documented in [ST] PH plots (right-censored), not here.
# - Examples 10 and 11 omit `stset` because catheter.dta and drugtr.dta are
#   assumed already stset (or remembered from prior examples).

test_that("ST manual 014 stcox postestimation: Example 1 baseline survivor function (stan3.dta)", {
  res <- run_manual_example(
    c(
      'use "stan3.dta", clear',
      'generate age40 = age - 40',
      'generate year70 = year - 70',
      'display "EX1_FIT_BEGIN"',
      'stcox age40 posttran surg year70, nolog',
      'predict s, basesurv',
      'display "EX1_SUM_BEGIN"',
      'summarize s',
      'sort _t id',
      'display "EX1_LIST_BEGIN"',
      'list id _t0 _t _d s in 1/20',
      'line s _t, sort c(J)',
      'graph export "stcoxpe_ex1_basesurv.svg", replace',
      'display "EX1_KM_BEGIN"',
      'sts generate s1 = s',
      'stcox, estimate',
      'predict double s2, basesurv',
      'generate double diff_s = abs(s1 - s2)',
      'summarize diff_s'
    ),
    data = "stan3"
  )

  expect_identical(res$status, 0L, info = res$output)

  fit <- manual_section(res, "EX1_FIT_BEGIN", "EX1_SUM_BEGIN")
  expect_manual_row_approx(fit, "No\\. of subjects\\s*=", 103, tol = 0, label = "ex1 subj")
  expect_manual_row_approx(fit, "Number of obs\\s*=", 172, tol = 0, label = "ex1 N")
  expect_manual_row_approx(fit, "No\\. of failures\\s*=", 75, tol = 0, label = "ex1 fail")
  expect_manual_row_approx(fit, "Time at risk\\s*=", 31938.1, tol = 0.2, label = "ex1 risk")
  expect_manual_row_approx(fit, "LR chi2\\(4\\)\\s*=", 17.56, tol = 0.02, label = "ex1 LR chi2")
  expect_manual_row_approx(fit, "Log likelihood\\s*=", -289.53378, tol = 1e-3, label = "ex1 ll")
  expect_manual_row_approx(fit, "^\\s*age40\\s+", c(1.030224, 0.0143201, 2.14, 0.032, 1.002536, 1.058677), tol = 1e-3, label = "ex1 age40")
  expect_manual_row_approx(fit, "^\\s*posttran\\s+", c(0.9787243, 0.3032597, -0.07, 0.945, 0.5332291, 1.796416), tol = 1e-3, label = "ex1 posttran")
  expect_manual_row_approx(fit, "^\\s*surgery\\s+", c(0.3738278, 0.163204, -2.25, 0.024, 0.1588759, 0.8796), tol = 1e-3, label = "ex1 surgery")
  expect_manual_row_approx(fit, "^\\s*year70\\s+", c(0.8873107, 0.059808, -1.77, 0.076, 0.7775022, 1.012628), tol = 1e-3, label = "ex1 year70")

  sm <- manual_section(res, "EX1_SUM_BEGIN", "EX1_LIST_BEGIN")
  expect_manual_row_approx(sm, "^\\s*s\\s+", c(172, 0.6291871, 0.2530009, 0.130666, 0.9908968), tol = 1e-3, label = "ex1 sum s")

  lst <- manual_section(res, "EX1_LIST_BEGIN", "EX1_KM_BEGIN")
  expect_manual_row_approx(lst, "^\\s*1\\.\\s+", c(3, 0, 1, 0, 0.9908968), tol = 1e-4, label = "ex1 row 1")
  expect_manual_row_approx(lst, "^\\s*5\\.\\s+", c(39, 0, 2, 0, 0.9633915), tol = 1e-4, label = "ex1 row 5")
  expect_manual_row_approx(lst, "^\\s*11\\.\\s+", c(6, 0, 3, 1, 0.9356873), tol = 1e-4, label = "ex1 row 11")
  expect_manual_row_approx(lst, "^\\s*19\\.\\s+", c(38, 0, 5, 0, 0.9264087), tol = 1e-4, label = "ex1 row 19")

  expect_manual_plot_saved(res, "stcoxpe_ex1_basesurv.svg")

  km <- manual_section(res, "EX1_KM_BEGIN")
  expect_manual_row_approx(km, "^\\s*diff_s\\s+", c(172, 0, 0, 0, 0), tol = 1e-10, label = "ex1 s1==s2")
})

test_that("ST manual 014 stcox postestimation: Examples 2 and 3 basechazard and basehc (stan3.dta)", {
  res <- run_manual_example(
    c(
      'use "stan3.dta", clear',
      'generate age40 = age - 40',
      'generate year70 = year - 70',
      'stcox age40 posttran surg year70',
      'predict ch, basechazard',
      'line ch _t, sort c(J)',
      'graph export "stcoxpe_ex2_basechazard.svg", replace',
      'display "EX3_BASEHC_BEGIN"',
      'predict double h, basehc',
      'list id _t0 _t _d h in 1/10',
      'display "EX3_BOTH_BEGIN"',
      'predict double s, basesurv',
      'list id _t0 _t _d h s in 1/10',
      'display "EX3_SORT_BEGIN"',
      'gsort +_t -_d',
      'list id _t0 _t _d h s in 1/18',
      'display "EX3_MANUAL_BEGIN"',
      'sort _t _d',
      'by _t: keep if _d & _n==_N',
      'generate double s2 = 1-h',
      'replace s2 = s2[_n-1]*s2 if _n>1',
      'generate double diff_s2 = abs(s - s2)',
      'summarize diff_s2'
    ),
    data = "stan3"
  )

  expect_identical(res$status, 0L, info = res$output)

  expect_manual_plot_saved(res, "stcoxpe_ex2_basechazard.svg")

  hc <- manual_section(res, "EX3_BASEHC_BEGIN", "EX3_BOTH_BEGIN")
  expect_manual_output_match(hc, "\\(97 missing values generated\\)")
  expect_manual_row_approx(hc, "^\\s*1\\.\\s+", c(1, 0, 50, 1, 0.01503465), tol = 1e-5, label = "ex3 row 1")
  expect_manual_row_approx(hc, "^\\s*2\\.\\s+", c(2, 0, 6, 1, 0.02035303), tol = 1e-5, label = "ex3 row 2")
  expect_manual_row_approx(hc, "^\\s*4\\.\\s+", c(3, 1, 16, 1, 0.03339642), tol = 1e-5, label = "ex3 row 4")
  expect_manual_row_approx(hc, "^\\s*6\\.\\s+", c(4, 36, 39, 1, 0.01365406), tol = 1e-5, label = "ex3 row 6")
  expect_manual_row_approx(hc, "^\\s*7\\.\\s+", c(5, 0, 18, 1, 0.01167142), tol = 1e-5, label = "ex3 row 7")
  expect_manual_row_approx(hc, "^\\s*8\\.\\s+", c(6, 0, 3, 1, 0.02875689), tol = 1e-5, label = "ex3 row 8")
  expect_manual_row_approx(hc, "^\\s*10\\.\\s+", c(7, 51, 675, 1, 0.06215003), tol = 1e-5, label = "ex3 row 10")

  both <- manual_section(res, "EX3_BOTH_BEGIN", "EX3_SORT_BEGIN")
  expect_manual_row_approx(both, "^\\s*1\\.\\s+", c(1, 0, 50, 1, 0.01503465, 0.68100303), tol = 1e-5, label = "ex3 both 1")
  expect_manual_row_approx(both, "^\\s*2\\.\\s+", c(2, 0, 6, 1, 0.02035303, 0.89846438), tol = 1e-5, label = "ex3 both 2")
  expect_manual_row_approx(both, "^\\s*10\\.\\s+", c(7, 51, 675, 1, 0.06215003, 0.26115633), tol = 1e-5, label = "ex3 both 10")

  srt <- manual_section(res, "EX3_SORT_BEGIN", "EX3_MANUAL_BEGIN")
  expect_manual_row_approx(srt, "^\\s*1\\.\\s+", c(15, 0, 1, 1, 0.00910319, 0.99089681), tol = 1e-5, label = "ex3 sort 1")
  expect_manual_row_approx(srt, "^\\s*5\\.\\s+\\d+\\s+", c(0, 2, 1, 0.02775802, 0.96339147), tol = 1e-5, label = "ex3 sort 5")
  expect_manual_row_approx(srt, "^\\s*11\\.\\s+\\d+\\s+", c(0, 3, 1, 0.02875689, 0.93568733), tol = 1e-5, label = "ex3 sort 11")

  man <- manual_section(res, "EX3_MANUAL_BEGIN")
  expect_manual_row_approx(man, "^\\s*diff_s2\\s+", c(63, 0, 0, 0, 0), tol = 1e-10, label = "ex3 s==s2")
})

test_that("ST manual 014 stcox postestimation: making baseline reasonable (stan3.dta)", {
  res <- run_manual_example(
    c(
      'use "stan3.dta", clear',
      'stcox age posttran surg year',
      'predict ch, basechazard',
      'predict s, basesurv',
      'display "UNCENTERED_BEGIN"',
      'summarize ch s',
      'drop ch s',
      'generate age40 = age - 40',
      'generate year70 = year - 70',
      'stcox age40 posttran surg year70',
      'predict ch, basechazard',
      'predict s, basesurv',
      'display "CENTERED_BEGIN"',
      'summarize ch s'
    ),
    data = "stan3"
  )

  expect_identical(res$status, 0L, info = res$output)

  unc <- manual_section(res, "UNCENTERED_BEGIN", "CENTERED_BEGIN")
  expect_manual_row_approx(unc, "^\\s*ch\\s+", c(172, 745.1134, 682.8671, 11.88239, 2573.637), rel_tol = 1e-3, label = "uncentered ch")
  expect_manual_row_approx(unc, "^\\s*s\\s+", c(172, 1.45e-07, 9.43e-07, 0, 6.24e-06), tol = 1e-8, rel_tol = 1e-2, label = "uncentered s")

  cen <- manual_section(res, "CENTERED_BEGIN")
  expect_manual_row_approx(cen, "^\\s*ch\\s+", c(172, 0.5685743, 0.521076, 0.0090671, 1.963868), tol = 1e-3, label = "centered ch")
  expect_manual_row_approx(cen, "^\\s*s\\s+", c(172, 0.6291871, 0.2530009, 0.130666, 0.9908968), tol = 1e-3, label = "centered s")
})

test_that("ST manual 014 stcox postestimation: Examples 4-8 residuals and influence diagnostics (drugtr.dta)", {
  res <- run_manual_example(
    c(
      'use "drugtr.dta", clear',
      'stset studytime, failure(died)',
      'display "EX4_BEGIN"',
      'stcox age drug, nolog',
      'predict cs, csnell',
      'stset cs, failure(died)',
      'sts generate H = na',
      'line H cs cs, sort ytitle("") clstyle(. refline)',
      'graph export "stcoxpe_ex4_csnell.svg", replace',
      'quietly stset studytime, failure(died)',
      'quietly stcox age drug',
      'estat gofplot',
      'graph export "stcoxpe_ex4_gofplot.svg", replace',
      'display "EX5_BEGIN"',
      'use "drugtr.dta", clear',
      'stset studytime, failure(died)',
      'stcox drug',
      'predict mg, mgale',
      'lowess mg age, mean noweight title("") note("") m(o)',
      'graph export "stcoxpe_ex5_mgale.svg", replace',
      'display "EX6_BEGIN"',
      'drop mg',
      'stcox drug age',
      'predict mg, mgale',
      'predict xb, xb',
      'scatter mg xb',
      'graph export "stcoxpe_ex6_mg_xb.svg", replace',
      'predict dev, deviance',
      'scatter dev xb',
      'graph export "stcoxpe_ex6_dev_xb.svg", replace',
      'display "EX7_BEGIN"',
      'use "drugtr.dta", clear',
      'stset studytime, failure(died)',
      'stcox age drug',
      'predict df*, dfbeta',
      'generate obs = _n',
      'scatter df1 studytime, yline(0) mlabel(obs)',
      'graph export "stcoxpe_ex7_dfbeta1.svg", replace',
      'scatter df2 studytime, yline(0) mlabel(obs)',
      'graph export "stcoxpe_ex7_dfbeta2.svg", replace',
      'display "EX8_BEGIN"',
      'predict ld, ldisplace',
      'predict lmax, lmax',
      'list _t0 _t _d ld lmax in 1/10',
      'scatter ld studytime, mlabel(obs)',
      'graph export "stcoxpe_ex8_ldisplace.svg", replace'
    ),
    data = "drugtr"
  )

  expect_identical(res$status, 0L, info = res$output)

  ex4 <- manual_section(res, "EX4_BEGIN", "EX5_BEGIN")
  expect_manual_row_approx(ex4, "LR chi2\\(2\\)\\s*=", 33.18, tol = 0.02, label = "ex4 LR chi2")
  expect_manual_row_approx(ex4, "Log likelihood\\s*=", -83.323546, tol = 1e-4, label = "ex4 ll")
  expect_manual_row_approx(ex4, "^\\s*age\\s+", c(1.120325, 0.0417711, 3.05, 0.002, 1.041375, 1.20526), tol = 1e-3, label = "ex4 age")
  expect_manual_row_approx(ex4, "^\\s*drug\\s+", c(0.1048772, 0.0477017, -4.96, 0.000, 0.0430057, 0.2557622), tol = 1e-3, label = "ex4 drug")

  expect_manual_plot_saved(res, "stcoxpe_ex4_csnell.svg")
  expect_manual_plot_saved(res, "stcoxpe_ex4_gofplot.svg")
  expect_manual_plot_saved(res, "stcoxpe_ex5_mgale.svg")
  expect_manual_plot_saved(res, "stcoxpe_ex6_mg_xb.svg")
  expect_manual_plot_saved(res, "stcoxpe_ex6_dev_xb.svg")
  expect_manual_plot_saved(res, "stcoxpe_ex7_dfbeta1.svg")
  expect_manual_plot_saved(res, "stcoxpe_ex7_dfbeta2.svg")
  expect_manual_plot_saved(res, "stcoxpe_ex8_ldisplace.svg")

  ex8 <- manual_section(res, "EX8_BEGIN")
  expect_manual_row_approx(ex8, "^\\s*1\\.\\s+", c(0, 1, 1, 0.0059511, 0.0735375), tol = 1e-4, label = "ex8 row 1")
  expect_manual_row_approx(ex8, "^\\s*2\\.\\s+", c(0, 1, 1, 0.032366, 0.1124505), tol = 1e-4, label = "ex8 row 2")
  expect_manual_row_approx(ex8, "^\\s*3\\.\\s+", c(0, 2, 1, 0.0038388, 0.0686295), tol = 1e-4, label = "ex8 row 3")
  expect_manual_row_approx(ex8, "^\\s*4\\.\\s+", c(0, 3, 1, 0.0481942, 0.0113989), tol = 1e-4, label = "ex8 row 4")
  expect_manual_row_approx(ex8, "^\\s*5\\.\\s+", c(0, 4, 1, 0.0078195, 0.0331513), tol = 1e-4, label = "ex8 row 5")
  expect_manual_row_approx(ex8, "^\\s*6\\.\\s+", c(0, 4, 1, 0.0019887, 0.0308102), tol = 1e-4, label = "ex8 row 6")
  expect_manual_row_approx(ex8, "^\\s*7\\.\\s+", c(0, 5, 1, 0.0069245, 0.0614247), tol = 1e-4, label = "ex8 row 7")
  expect_manual_row_approx(ex8, "^\\s*8\\.\\s+", c(0, 5, 1, 0.0051647, 0.0763283), tol = 1e-4, label = "ex8 row 8")
  expect_manual_row_approx(ex8, "^\\s*9\\.\\s+", c(0, 8, 1, 0.0021315, 0.0353402), tol = 1e-4, label = "ex8 row 9")
  expect_manual_row_approx(ex8, "^\\s*10\\.\\s+", c(0, 8, 0, 0.0116187, 0.1179539), tol = 1e-4, label = "ex8 row 10")
})

test_that("ST manual 014 stcox postestimation: Example 9 multiple-record ldisplace (stan3.dta)", {
  res <- run_manual_example(
    c(
      'use "stan3.dta", clear',
      'stset',
      'list id _t0 _t _d age posttran surgery year in 1/10',
      'stcox age posttran surg year',
      'display "EX9_LD_BEGIN"',
      'predict ld, ldisplace',
      'list id _t0 _t _d age posttran surgery year ld in 1/10',
      'drop ld',
      'display "EX9_PARTIAL_BEGIN"',
      'predict ld, ldisplace partial'
    ),
    data = "stan3"
  )

  expect_identical(res$status, 0L, info = res$output)

  ld <- manual_section(res, "EX9_LD_BEGIN", "EX9_PARTIAL_BEGIN")
  expect_manual_output_match(ld, "\\(69 missing values generated\\)")
  expect_manual_row_approx(ld, "^\\s*1\\.\\s+", c(1, 0, 50, 1, 30, 0, 0, 67, 0.0596877), tol = 1e-4, label = "ex9 row 1")
  expect_manual_row_approx(ld, "^\\s*2\\.\\s+", c(2, 0, 6, 1, 51, 0, 0, 68, 0.0154667), tol = 1e-4, label = "ex9 row 2")
  expect_manual_row_approx(ld, "^\\s*4\\.\\s+", c(3, 1, 16, 1, 54, 1, 0, 68, 0.0298421), tol = 1e-4, label = "ex9 row 4")
  expect_manual_row_approx(ld, "^\\s*6\\.\\s+", c(4, 36, 39, 1, 40, 1, 0, 68, 0.0359712), tol = 1e-4, label = "ex9 row 6")
  expect_manual_row_approx(ld, "^\\s*7\\.\\s+", c(5, 0, 18, 1, 20, 0, 0, 68, 0.1260891), tol = 1e-4, label = "ex9 row 7")
  expect_manual_row_approx(ld, "^\\s*8\\.\\s+", c(6, 0, 3, 1, 54, 0, 0, 68, 0.0199614), tol = 1e-4, label = "ex9 row 8")
  expect_manual_row_approx(ld, "^\\s*10\\.\\s+", c(7, 51, 675, 1, 50, 1, 0, 68, 0.0659499), tol = 1e-4, label = "ex9 row 10")
  expect_manual_output_match(ld, "^\\s*3\\.\\s+3\\s+0\\s+1\\s+0\\s+54\\s+0\\s+0\\s+68\\s+\\.")

  part <- manual_section(res, "EX9_PARTIAL_BEGIN")
  expect_manual_output_no_match(part, "missing values generated")
})

test_that("ST manual 014 stcox postestimation: tvc() restriction r(198) and stsplit workaround (drugtr.dta)", {
  res <- run_manual_example(
    c(
      'use "drugtr.dta", clear',
      'display "TVC_BEGIN"',
      'stcox drug age, tvc(age) nolog',
      'display "TVC_ERR_BEGIN"',
      'capture noisily predict dev, deviance',
      'display "RC=" _rc',
      'display "SPLIT_BEGIN"',
      'generate id = _n',
      'streset, id(id)',
      'stsplit, at(failures)',
      'stcox drug age c.age#c._t, nolog',
      'predict dev, deviance',
      'summarize dev'
    ),
    data = "drugtr"
  )

  expect_identical(res$status, 0L, info = res$output)

  tvc <- manual_section(res, "TVC_BEGIN", "TVC_ERR_BEGIN")
  expect_manual_row_approx(tvc, "LR chi2\\(3\\)\\s*=", 33.63, tol = 0.02, label = "tvc LR chi2")
  expect_manual_row_approx(tvc, "Log likelihood\\s*=", -83.095036, tol = 1e-3, label = "tvc ll")
  expect_manual_row_approx(tvc, "^\\s*drug\\s+", c(0.1059862, 0.0478178, -4.97, 0.000, 0.0437737, 0.2566171), tol = 1e-3, label = "tvc drug")
  expect_manual_row_approx(tvc, "^\\s*age\\s+", c(1.156977, 0.07018, 2.40, 0.016, 1.027288, 1.303037), occurrence = 1L, tol = 1e-3, label = "tvc main age")
  expect_manual_row_approx(tvc, "^\\s*age\\s+", c(0.9970966, 0.0042415, -0.68, 0.494, 0.988818, 1.005445), occurrence = 2L, tol = 1e-3, label = "tvc tvc age")

  err <- manual_section(res, "TVC_ERR_BEGIN", "SPLIT_BEGIN")
  expect_manual_output_match(err, "not allowed after estimation with tvc\\(\\)")
  expect_manual_num_approx(err, "RC", 198, tol = 0, label = "tvc predict rc")

  spl <- manual_section(res, "SPLIT_BEGIN")
  expect_manual_output_match(spl, "\\(21 failure times\\)")
  expect_manual_output_match(spl, "\\(534 observations \\(episodes\\) created\\)")
  expect_manual_row_approx(spl, "No\\. of subjects\\s*=", 48, tol = 0, label = "split subj")
  expect_manual_row_approx(spl, "Number of obs\\s*=", 582, tol = 0, label = "split N")
  expect_manual_row_approx(spl, "LR chi2\\(3\\)\\s*=", 33.63, tol = 0.02, label = "split LR chi2")
  expect_manual_row_approx(spl, "Log likelihood\\s*=", -83.095036, tol = 1e-3, label = "split ll")
  expect_manual_row_approx(spl, "^\\s*c\\.age#c\\._t\\s+", c(0.9970966, 0.0042415, -0.68, 0.494, 0.988818, 1.005445), tol = 1e-3, label = "split interaction")
  expect_manual_output_match(spl, "\\(534 missing values generated\\)")
  expect_manual_row_approx(spl, "^\\s*dev\\s+", c(48, 0.0658485, 1.020993, -1.804876, 2.065424), tol = 1e-3, label = "split sum dev")
})

test_that("ST manual 014 stcox postestimation: Example 10 shared frailty log frailties (catheter.dta)", {
  res <- run_manual_example(
    c(
      'use "catheter.dta", clear',
      'quietly stcox age female, shared(patient)',
      'predict nu, effects',
      'sort nu',
      'display "EX10_LOW_BEGIN"',
      'list patient nu in 1/2',
      'display "EX10_HIGH_BEGIN"',
      'list patient nu in 75/L'
    ),
    data = "catheter"
  )

  expect_identical(res$status, 0L, info = res$output)

  low <- manual_section(res, "EX10_LOW_BEGIN", "EX10_HIGH_BEGIN")
  expect_manual_row_approx(low, "^\\s*1\\.\\s+", c(21, -2.448707), tol = 1e-3, label = "ex10 low 1")
  expect_manual_row_approx(low, "^\\s*2\\.\\s+", c(21, -2.448707), tol = 1e-3, label = "ex10 low 2")

  hi <- manual_section(res, "EX10_HIGH_BEGIN")
  expect_manual_row_approx(hi, "^\\s*75\\.\\s+", c(7, 0.5187159), tol = 1e-3, label = "ex10 high 75")
  expect_manual_row_approx(hi, "^\\s*76\\.\\s+", c(7, 0.5187159), tol = 1e-3, label = "ex10 high 76")
})

test_that("ST manual 014 stcox postestimation: Examples 11 and 12 estat concordance (drugtr.dta)", {
  res <- run_manual_example(
    c(
      'use "drugtr.dta", clear',
      'display "EX11_FIT_BEGIN"',
      'stcox drug age',
      'display "EX11_HARRELL_BEGIN"',
      'estat concordance, noshow',
      'display "EX12_GH_BEGIN"',
      'estat concordance, noshow gheller'
    ),
    data = "drugtr"
  )

  expect_identical(res$status, 0L, info = res$output)

  fit <- manual_section(res, "EX11_FIT_BEGIN", "EX11_HARRELL_BEGIN")
  expect_manual_row_approx(fit, "LR chi2\\(2\\)\\s*=", 33.18, tol = 0.02, label = "ex11 LR chi2")
  expect_manual_row_approx(fit, "Log likelihood\\s*=", -83.323546, tol = 1e-4, label = "ex11 ll")

  har <- manual_section(res, "EX11_HARRELL_BEGIN", "EX12_GH_BEGIN")
  expect_manual_output_match(har, "Harrell's C concordance statistic")
  expect_manual_row_approx(har, "Number of subjects \\(N\\)\\s*=", 48, tol = 0, label = "ex11 N")
  expect_manual_row_approx(har, "Number of comparison pairs \\(P\\)\\s*=", 849, tol = 0, label = "ex11 P")
  expect_manual_row_approx(har, "Number of orderings as expected \\(E\\)\\s*=", 679, tol = 0, label = "ex11 E")
  expect_manual_row_approx(har, "Number of tied predictions \\(T\\)\\s*=", 15, tol = 0, label = "ex11 T")
  expect_manual_row_approx(har, "Harrell's C\\s*=\\s*\\(E \\+ T/2\\) / P\\s*=", 0.8086, tol = 1e-3, label = "ex11 C")
  expect_manual_row_approx(har, "Somers' D\\s*=", 0.6172, tol = 1e-3, label = "ex11 D")

  gh <- manual_section(res, "EX12_GH_BEGIN")
  expect_manual_output_match(gh, "Gonen and Heller's K concordance statistic")
  expect_manual_row_approx(gh, "Number of subjects \\(N\\)\\s*=", 48, tol = 0, label = "ex12 N")
  expect_manual_row_approx(gh, "Gonen and Heller's K\\s*=", 0.7748, tol = 1e-3, label = "ex12 K")
  expect_manual_row_approx(gh, "Somers' D\\s*=", 0.5496, tol = 1e-3, label = "ex12 D")
})
