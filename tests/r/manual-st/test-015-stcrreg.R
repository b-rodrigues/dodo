# Stata 19 Survival Analysis Reference Manual — stcrreg
# https://www.stata.com/manuals/ststcrreg.pdf
#
# Worked examples:
# - Example 1: Cervical cancer study + noshr replay (hypoxia.dta)
# - Example 2: CIF curves after stcrreg (hypoxia.dta)
# - Example 3: Multiple competing-event types — UDCA in PBC (udca.dta)
# - Example 4: stcrreg vs cause-specific stcox for HIV/SI (hiv_si.dta)
# - Example 5: Multiple records per subject — hospital-acquired pneumonia (pneumonia.dta)
# - Example 6: Option tvc() and testing proportional subhazards (hypoxia.dta)

test_that("ST manual 015 stcrreg: Examples 1 and 2 cervical cancer study (hypoxia.dta)", {
  res <- run_manual_example(
    c(
      'use "hypoxia.dta", clear',
      'stset dftime, failure(failtype == 1)',
      'display "EX1_SHR_BEGIN"',
      'stcrreg ifp tumsize pelnode, compete(failtype == 2)',
      'display "EX1_NOSHR_BEGIN"',
      'stcrreg, noshr',
      'display "EX2_CURVE_BEGIN"',
      'stcurve, cif at(ifp=(5 20) pelnode=0)',
      'graph export "stcrreg_ex2_cif.svg", replace'
    ),
    data = "hypoxia"
  )

  expect_identical(res$status, 0L, info = res$output)

  shr <- manual_section(res, "EX1_SHR_BEGIN", "EX1_NOSHR_BEGIN")
  expect_manual_output_match(shr, "Competing-risks regression")
  expect_manual_row_approx(shr, "No\\. of obs\\s*=", 109, tol = 0, label = "ex1 N")
  expect_manual_row_approx(shr, "No\\. of subjects\\s*=", 109, tol = 0, label = "ex1 subj")
  expect_manual_row_approx(shr, "No\\. failed\\s*=", 33, tol = 0, label = "ex1 failed")
  expect_manual_row_approx(shr, "No\\. competing\\s*=", 17, tol = 0, label = "ex1 competing")
  expect_manual_row_approx(shr, "No\\. censored\\s*=", 59, tol = 0, label = "ex1 censored")
  expect_manual_row_approx(shr, "Wald chi2\\(3\\)\\s*=", 33.21, tol = 0.05, label = "ex1 Wald")
  expect_manual_row_approx(shr, "Log pseudolikelihood\\s*=", -138.5308, tol = 1e-3, label = "ex1 ll")
  expect_manual_row_approx(shr, "Prob > chi2\\s*=", 0.0000, tol = 1e-4, label = "ex1 p")
  expect_manual_row_approx(shr, "^\\s*ifp\\s+", c(1.033206, 0.0178938, 1.89, 0.059, 0.9987231, 1.068879), tol = 1e-3, label = "ex1 ifp SHR")
  expect_manual_row_approx(shr, "^\\s*tumsize\\s+", c(1.297332, 0.1271191, 2.66, 0.008, 1.070646, 1.572013), tol = 1e-3, label = "ex1 tumsize SHR")
  expect_manual_row_approx(shr, "^\\s*pelnode\\s+", c(0.4588123, 0.1972067, -1.81, 0.070, 0.1975931, 1.065365), tol = 1e-3, label = "ex1 pelnode SHR")

  noshr <- manual_section(res, "EX1_NOSHR_BEGIN", "EX2_CURVE_BEGIN")
  expect_manual_row_approx(noshr, "Wald chi2\\(3\\)\\s*=", 33.21, tol = 0.05, label = "ex1 noshr Wald")
  expect_manual_row_approx(noshr, "Log pseudolikelihood\\s*=", -138.5308, tol = 1e-3, label = "ex1 noshr ll")
  expect_manual_row_approx(noshr, "^\\s*ifp\\s+", c(0.0326664, 0.0173188, 1.89, 0.059, -0.0012777, 0.0666105), tol = 1e-3, label = "ex1 ifp coef")
  expect_manual_row_approx(noshr, "^\\s*tumsize\\s+", c(0.2603096, 0.0979851, 2.66, 0.008, 0.0682623, 0.4523568), tol = 1e-3, label = "ex1 tumsize coef")
  expect_manual_row_approx(noshr, "^\\s*pelnode\\s+", c(-0.779114, 0.4298199, -1.81, 0.070, -1.621546, 0.0633175), tol = 1e-3, label = "ex1 pelnode coef")

  expect_manual_plot_saved(res, "stcrreg_ex2_cif.svg")
})

test_that("ST manual 015 stcrreg: Example 3 multiple competing-event types (udca.dta)", {
  res <- run_manual_example(
    c(
      'use "udca.dta", clear',
      'list if id == 8',
      'stset eventtime [iw=wt], failure(etype == 3) origin(entry)',
      'display "EX3_BEGIN"',
      'stcrreg treat lbili stage, compete(etype == 1 2 4 5 6 7 8) vce(cluster id)'
    ),
    data = "udca"
  )

  expect_identical(res$status, 0L, info = res$output)

  ex3 <- manual_section(res, "EX3_BEGIN")
  expect_manual_output_match(ex3, "Competing-risks regression")
  expect_manual_row_approx(ex3, "No\\. of obs\\s*=", 170, tol = 0, label = "ex3 N")
  expect_manual_row_approx(ex3, "No\\. of subjects\\s*=", 170, tol = 0, label = "ex3 subj")
  expect_manual_row_approx(ex3, "No\\. failed\\s*=", 13, tol = 0, label = "ex3 failed")
  expect_manual_row_approx(ex3, "No\\. competing\\s*=", 59, tol = 0, label = "ex3 competing")
  expect_manual_row_approx(ex3, "No\\. censored\\s*=", 98, tol = 0, label = "ex3 censored")
  expect_manual_row_approx(ex3, "Wald chi2\\(3\\)\\s*=", 1.89, tol = 0.05, label = "ex3 Wald")
  expect_manual_row_approx(ex3, "Log pseudolikelihood\\s*=", -61.669225, tol = 1e-3, label = "ex3 ll")
  expect_manual_row_approx(ex3, "Prob > chi2\\s*=", 0.5955, tol = 2e-3, label = "ex3 p")
  expect_manual_output_match(ex3, "Std\\. err\\. adjusted for 170 clusters in id")
  expect_manual_row_approx(ex3, "^\\s*treat\\s+", c(0.5785214, 0.3238038, -0.98, 0.328, 0.1931497, 1.732786), tol = 1e-3, label = "ex3 treat")
  expect_manual_row_approx(ex3, "^\\s*lbili\\s+", c(1.012415, 0.367095, 0.03, 0.973, 0.4974143, 2.060623), tol = 1e-3, label = "ex3 lbili")
  expect_manual_row_approx(ex3, "^\\s*stage\\s+", c(0.5537101, 0.3305371, -0.99, 0.322, 0.1718534, 1.78405), tol = 1e-3, label = "ex3 stage")
})

test_that("ST manual 015 stcrreg: Example 4 stcrreg vs cause-specific stcox (hiv_si.dta)", {
  res <- run_manual_example(
    c(
      'use "hiv_si.dta", clear',
      'stset time, failure(status == 2)',
      'display "EX4_CR_BEGIN"',
      'stcrreg ccr5, compete(status == 1)',
      'stcurve, cif at(ccr5=(0 1)) title(SI) range(0 13) yscale(range(0 0.5))',
      'graph export "stcrreg_ex4_cif_cr.svg", replace',
      'display "EX4_COX_SI_BEGIN"',
      'stcox ccr5',
      'stset time, failure(status == 1)',
      'display "EX4_COX_AIDS_BEGIN"',
      'stcox ccr5',
      'display "EX4_CS_CIF_BEGIN"',
      'stset time, failure(status == 2)',
      'stcox ccr5',
      'predict h_si_0, basehc',
      'generate h_si_1 = h_si_0*exp(_b[ccr5])',
      'stset time, failure(status == 1)',
      'stcox ccr5',
      'predict h_aids_0, basehc',
      'gsort _t -_d',
      'by _t: replace h_aids_0 = . if _n > 1',
      'generate h_aids_1 = h_aids_0*exp(_b[ccr5])',
      'drop if missing(h_si_0) & missing(h_aids_0)',
      'replace h_aids_0 = 0 if missing(h_aids_0)',
      'replace h_aids_1 = 0 if missing(h_aids_1)',
      'replace h_si_0 = 0 if missing(h_si_0)',
      'replace h_si_1 = 0 if missing(h_si_1)',
      'sort _t',
      'generate S_0 = exp(sum(log(1- h_aids_0 - h_si_0)))',
      'generate S_1 = exp(sum(log(1- h_aids_1 - h_si_1)))',
      'generate cif_si_0 = sum(S_0[_n-1]*h_si_0)',
      'label var cif_si_0 "ccr5=0"',
      'generate cif_si_1 = sum(S_1[_n-1]*h_si_1)',
      'label var cif_si_1 "ccr5=1"',
      'twoway line cif_si* _t if _t<13, connect(J J) sort yscale(range(0 0.5)) title(SI) ytitle(Cumulative incidence) xtitle(Analysis time)',
      'graph export "stcrreg_ex4_cif_cox.svg", replace'
    ),
    data = "hiv_si"
  )

  expect_identical(res$status, 0L, info = res$output)

  cr <- manual_section(res, "EX4_CR_BEGIN", "EX4_COX_SI_BEGIN")
  expect_manual_row_approx(cr, "No\\. of obs\\s*=", 324, tol = 0, label = "ex4 cr N")
  expect_manual_row_approx(cr, "No\\. failed\\s*=", 107, tol = 0, label = "ex4 cr fail")
  expect_manual_row_approx(cr, "No\\. competing\\s*=", 113, tol = 0, label = "ex4 cr comp")
  expect_manual_row_approx(cr, "No\\. censored\\s*=", 104, tol = 0, label = "ex4 cr cens")
  expect_manual_row_approx(cr, "Wald chi2\\(1\\)\\s*=", 0.01, tol = 0.01, label = "ex4 cr Wald")
  expect_manual_row_approx(cr, "Log pseudolikelihood\\s*=", -579.06241, tol = 1e-2, label = "ex4 cr ll")
  expect_manual_row_approx(cr, "Prob > chi2\\s*=", 0.9172, tol = 2e-3, label = "ex4 cr p")
  expect_manual_row_approx(cr, "^\\s*ccr5\\s+", c(1.023865, 0.2324119, 0.10, 0.917, 0.6561827, 1.597574), tol = 1e-3, label = "ex4 cr ccr5")

  cox_si <- manual_section(res, "EX4_COX_SI_BEGIN", "EX4_COX_AIDS_BEGIN")
  expect_manual_output_match(cox_si, "Cox regression with no ties")
  expect_manual_row_approx(cox_si, "No\\. of failures\\s*=", 107, tol = 0, label = "ex4 si fail")
  expect_manual_row_approx(cox_si, "Time at risk\\s*=", 2261.96, tol = 0.1, label = "ex4 si risk")
  expect_manual_row_approx(cox_si, "LR chi2\\(1\\)\\s*=", 1.19, tol = 0.02, label = "ex4 si LR chi2")
  expect_manual_row_approx(cox_si, "Log likelihood\\s*=", -549.73443, tol = 1e-2, label = "ex4 si ll")
  expect_manual_row_approx(cox_si, "Prob > chi2\\s*=", 0.2748, tol = 2e-3, label = "ex4 si p")
  expect_manual_row_approx(cox_si, "^\\s*ccr5\\s+", c(0.7755334, 0.1846031, -1.07, 0.286, 0.4863914, 1.23656), tol = 1e-3, label = "ex4 si ccr5")

  cox_aids <- manual_section(res, "EX4_COX_AIDS_BEGIN", "EX4_CS_CIF_BEGIN")
  expect_manual_output_match(cox_aids, "Cox regression with Breslow method for ties")
  expect_manual_row_approx(cox_aids, "No\\. of failures\\s*=", 113, tol = 0, label = "ex4 aids fail")
  expect_manual_row_approx(cox_aids, "LR chi2\\(1\\)\\s*=", 21.98, tol = 0.02, label = "ex4 aids LR chi2")
  expect_manual_row_approx(cox_aids, "Log likelihood\\s*=", -555.37301, tol = 1e-2, label = "ex4 aids ll")
  expect_manual_row_approx(cox_aids, "Prob > chi2\\s*=", 0.0000, tol = 1e-4, label = "ex4 aids p")
  expect_manual_row_approx(cox_aids, "^\\s*ccr5\\s+", c(0.2906087, 0.0892503, -4.02, 0.000, 0.1591812, 0.530549), tol = 1e-3, label = "ex4 aids ccr5")

  cs <- manual_section(res, "EX4_CS_CIF_BEGIN")
  expect_manual_output_match(cs, "\\(217 missing values generated\\)")
  expect_manual_output_match(cs, "\\(211 missing values generated\\)")
  expect_manual_output_match(cs, "\\(105 observations deleted\\)")

  expect_manual_plot_saved(res, "stcrreg_ex4_cif_cr.svg")
  expect_manual_plot_saved(res, "stcrreg_ex4_cif_cox.svg")
  expect_manual_plots_distinct(res, c("stcrreg_ex4_cif_cr.svg", "stcrreg_ex4_cif_cox.svg"))
})

test_that("ST manual 015 stcrreg: Example 5 multiple records per subject (pneumonia.dta)", {
  res <- run_manual_example(
    c(
      'use "pneumonia.dta", clear',
      'stset ndays, id(id) failure(died)',
      'display "EX5_BEGIN"',
      'stcrreg age pneumonia, compete(discharged) noshow nolog'
    ),
    data = "pneumonia"
  )

  expect_identical(res$status, 0L, info = res$output)

  ex5 <- manual_section(res, "EX5_BEGIN")
  expect_manual_row_approx(ex5, "No\\. of obs\\s*=", 957, tol = 0, label = "ex5 N")
  expect_manual_row_approx(ex5, "No\\. of subjects\\s*=", 855, tol = 0, label = "ex5 subj")
  expect_manual_row_approx(ex5, "No\\. failed\\s*=", 178, tol = 0, label = "ex5 fail")
  expect_manual_row_approx(ex5, "No\\. competing\\s*=", 641, tol = 0, label = "ex5 comp")
  expect_manual_row_approx(ex5, "No\\. censored\\s*=", 36, tol = 0, label = "ex5 cens")
  expect_manual_row_approx(ex5, "Wald chi2\\(2\\)\\s*=", 121.21, tol = 0.2, label = "ex5 Wald")
  expect_manual_row_approx(ex5, "Log pseudolikelihood\\s*=", -1128.6096, tol = 1e-2, label = "ex5 ll")
  expect_manual_output_match(ex5, "Std\\. err\\. adjusted for 855 clusters in id")
  expect_manual_row_approx(ex5, "^\\s*age\\s+", c(1.021612, 0.0076443, 2.86, 0.004, 1.006739, 1.036705), tol = 1e-3, label = "ex5 age")
  expect_manual_row_approx(ex5, "^\\s*pneumonia\\s+", c(5.587052, 0.9641271, 9.97, 0.000, 3.983782, 7.835558), tol = 5e-3, label = "ex5 pneumonia")
})

test_that("ST manual 015 stcrreg: Example 6 tvc() proportional subhazards test (hypoxia.dta)", {
  res <- run_manual_example(
    c(
      'use "hypoxia.dta", clear',
      'stset dftime, failure(failtype == 1)',
      'display "EX6_BEGIN"',
      'stcrreg ifp tumsize pelnode, compete(failtype == 2) tvc(ifp tumsize pelnode) noshr'
    ),
    data = "hypoxia"
  )

  expect_identical(res$status, 0L, info = res$output)

  ex6 <- manual_section(res, "EX6_BEGIN")
  expect_manual_row_approx(ex6, "No\\. of obs\\s*=", 109, tol = 0, label = "ex6 N")
  expect_manual_row_approx(ex6, "No\\. failed\\s*=", 33, tol = 0, label = "ex6 fail")
  expect_manual_row_approx(ex6, "No\\. competing\\s*=", 17, tol = 0, label = "ex6 comp")
  expect_manual_row_approx(ex6, "No\\. censored\\s*=", 59, tol = 0, label = "ex6 cens")
  expect_manual_row_approx(ex6, "Wald chi2\\(6\\)\\s*=", 44.93, tol = 0.1, label = "ex6 Wald")
  expect_manual_row_approx(ex6, "Log pseudolikelihood\\s*=", -136.79, tol = 1e-2, label = "ex6 ll")
  expect_manual_row_approx(ex6, "^\\s*ifp\\s+", c(0.0262093, 0.0174458, 1.50, 0.133, -0.0079838, 0.0604025), occurrence = 1L, tol = 1e-3, label = "ex6 main ifp")
  expect_manual_row_approx(ex6, "^\\s*tumsize\\s+", c(0.37897, 0.1096628, 3.46, 0.001, 0.1640348, 0.5939052), occurrence = 1L, tol = 1e-3, label = "ex6 main tumsize")
  expect_manual_row_approx(ex6, "^\\s*pelnode\\s+", c(-0.766362, 0.473674, -1.62, 0.106, -1.694746, 0.162022), occurrence = 1L, tol = 1e-3, label = "ex6 main pelnode")
  expect_manual_row_approx(ex6, "^\\s*ifp\\s+", c(0.0055901, 0.0081809, 0.68, 0.494, -0.0104441, 0.0216243), occurrence = 2L, tol = 1e-3, label = "ex6 tvc ifp")
  expect_manual_row_approx(ex6, "^\\s*tumsize\\s+", c(-0.1415204, 0.0908955, -1.56, 0.119, -0.3196722, 0.0366314), occurrence = 2L, tol = 1e-3, label = "ex6 tvc tumsize")
  expect_manual_row_approx(ex6, "^\\s*pelnode\\s+", c(0.0610457, 0.5676173, 0.11, 0.914, -1.051464, 1.173555), occurrence = 2L, tol = 1e-3, label = "ex6 tvc pelnode")
  expect_manual_output_match(ex6, "Note: Variables in tvc equation interacted with _t\\.")
})
