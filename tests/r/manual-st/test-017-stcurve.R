# Stata 19 Survival Analysis Reference Manual — stcurve
# https://www.stata.com/manuals/ststcurve.pdf
#
# Worked examples:
# - Example 1: stcurve after stcox — survival at means, at1()/at2(), at() (drugtr.dta)
# - Example 2: stcurve after stcox — smoothed hazard on log scale (drugtr.dta)
# - Example 3: stcurve after streg — loglogistic survival and hazard (cancer.dta)
# - Example 4: stcurve after streg frailty — alpha1 vs unconditional hazard (catheter.dta)
# - Example 5: stcurve after stcrreg — CIF curves (hypoxia.dta)
# - Example 6: stcurve after stintreg and stintcox (cosmesis.dta)
# - Example 7: stcurve after stmgintcox + r(322) error check (aric.dta)
# - Example 8: Using at() with stcurve, atplot#opts(), and at((zero) _all) (drugtr.dta)
#
# Manual quirks noted:
# - Example 3's Figure 5 caption says "at mean age for placebo" though the plot
#   shows both drug=0 (placebo) and drug=1 (treatment).
# - Example 7 uses `sepevents`, which produces two separate graphs; exporting
#   with `graph export` after `sepevents` captures the active/final graph.

test_that("ST manual 017 stcurve: Examples 1 and 2 after stcox (drugtr.dta)", {
  res <- run_manual_example(
    c(
      'use "drugtr.dta", clear',
      'stcox age drug',
      'display "EX1_S0_BEGIN"',
      'stcurve, survival',
      'graph export "stcurve_ex1_surv.svg", replace',
      'display "EX1_AT12_BEGIN"',
      'stcurve, survival at1(drug=0) at2(drug=1)',
      'graph export "stcurve_ex1_surv_at12.svg", replace',
      'display "EX1_AT_BEGIN"',
      'stcurve, survival at(drug=(0 1))',
      'graph export "stcurve_ex1_surv_at.svg", replace',
      'display "EX2_HAZ_BEGIN"',
      'stcurve, hazard at(drug=(0 1)) kernel(gauss) yscale(log)',
      'graph export "stcurve_ex2_haz.svg", replace'
    ),
    data = "drugtr"
  )

  expect_identical(res$status, 0L, info = res$output)

  expect_manual_output_match(
    manual_section(res, "EX1_S0_BEGIN", "EX1_AT12_BEGIN"),
    "note: function evaluated at overall means of covariates\\."
  )
  expect_manual_output_match(
    manual_section(res, "EX1_AT12_BEGIN", "EX1_AT_BEGIN"),
    "note: function evaluated at specified values of selected covariates"
  )
  expect_manual_output_match(
    manual_section(res, "EX2_HAZ_BEGIN"),
    "note: function evaluated at specified values of selected covariates"
  )

  expect_manual_plot_saved(res, "stcurve_ex1_surv.svg")
  expect_manual_plot_saved(res, "stcurve_ex1_surv_at12.svg")
  expect_manual_plot_saved(res, "stcurve_ex1_surv_at.svg")
  expect_manual_plot_saved(res, "stcurve_ex2_haz.svg")
  expect_manual_plots_distinct(res, c("stcurve_ex1_surv.svg", "stcurve_ex1_surv_at.svg", "stcurve_ex2_haz.svg"))
})

test_that("ST manual 017 stcurve: Example 3 after streg loglogistic (cancer.dta)", {
  res <- run_manual_example(
    c(
      'use "cancer.dta", clear',
      'replace drug = drug==2 | drug==3',
      'stset studytime, failure(died)',
      'display "EX3_FIT_BEGIN"',
      'streg age drug, distribution(llogistic) nolog',
      'display "EX3_SURV_BEGIN"',
      'stcurve, survival ylabels(0 .5 1)',
      'graph export "stcurve_ex3_surv.svg", replace',
      'display "EX3_HAZ_BEGIN"',
      'stcurve, hazard',
      'graph export "stcurve_ex3_haz.svg", replace',
      'display "EX3_AT_BEGIN"',
      'stcurve, survival at(drug=(0 1)) ylabels(0 .5 1)',
      'graph export "stcurve_ex3_surv_at.svg", replace'
    ),
    data = "cancer"
  )

  expect_identical(res$status, 0L, info = res$output)

  fit <- manual_section(res, "EX3_FIT_BEGIN", "EX3_SURV_BEGIN")
  expect_manual_output_match(fit, "Loglogistic AFT regression")
  expect_manual_row_approx(fit, "No\\. of subjects\\s*=", 48, tol = 0, label = "ex3 subj")
  expect_manual_row_approx(fit, "No\\. of failures\\s*=", 31, tol = 0, label = "ex3 fail")
  expect_manual_row_approx(fit, "Time at risk\\s*=", 744, tol = 0, label = "ex3 risk")
  expect_manual_row_approx(fit, "LR chi2\\(2\\)\\s*=", 35.14, tol = 0.05, label = "ex3 LR chi2")
  expect_manual_row_approx(fit, "Log likelihood\\s*=", -43.21698, tol = 1e-3, label = "ex3 ll")
  expect_manual_row_approx(fit, "^\\s*age\\s+", c(-0.0803289, 0.0221598, -3.62, 0.000, -0.1237614, -0.0368964), tol = 1e-3, label = "ex3 age")
  expect_manual_row_approx(fit, "^\\s*drug\\s+", c(1.420237, 0.2502148, 5.68, 0.000, 0.9298251, 1.910649), tol = 1e-3, label = "ex3 drug")
  expect_manual_row_approx(fit, "^\\s*_cons\\s+", c(6.446711, 1.231914, 5.23, 0.000, 4.032204, 8.861218), tol = 2e-3, label = "ex3 _cons")
  expect_manual_row_approx(fit, "^\\s*/lngamma\\s+", c(-0.8456552, 0.1479337, -5.72, 0.000, -1.1356, -0.5557105), tol = 1e-3, label = "ex3 lngamma")
  expect_manual_row_approx(fit, "^\\s*gamma\\s+", c(0.429276, 0.0635044, 0.3212293, 0.5736646), tol = 1e-3, label = "ex3 gamma")

  expect_manual_plot_saved(res, "stcurve_ex3_surv.svg")
  expect_manual_plot_saved(res, "stcurve_ex3_haz.svg")
  expect_manual_plot_saved(res, "stcurve_ex3_surv_at.svg")
  expect_manual_plots_distinct(res, c("stcurve_ex3_surv.svg", "stcurve_ex3_haz.svg", "stcurve_ex3_surv_at.svg"))
})

test_that("ST manual 017 stcurve: Example 4 frailty alpha1 vs unconditional hazard (catheter.dta)", {
  res <- run_manual_example(
    c(
      'use "catheter.dta", clear',
      'stset time infect',
      'quietly streg age female, distribution(weibull) frailty(invgauss) shared(patient)',
      'display "EX4_A1_BEGIN"',
      'stcurve, hazard at(female=1) alpha1',
      'graph export "stcurve_ex4_alpha1.svg", replace',
      'display "EX4_UNC_BEGIN"',
      'stcurve, hazard at(female=1) unconditional',
      'graph export "stcurve_ex4_uncond.svg", replace'
    ),
    data = "catheter"
  )

  expect_identical(res$status, 0L, info = res$output)

  expect_manual_plot_saved(res, "stcurve_ex4_alpha1.svg")
  expect_manual_plot_saved(res, "stcurve_ex4_uncond.svg")
  expect_manual_plots_distinct(res, c("stcurve_ex4_alpha1.svg", "stcurve_ex4_uncond.svg"))
})

test_that("ST manual 017 stcurve: Example 5 after stcrreg (hypoxia.dta)", {
  res <- run_manual_example(
    c(
      'use "hypoxia.dta", clear',
      'stset dftime, fail(failtype==1)',
      'stcrreg ifp tumsize pelnode, compete(failtype==2)',
      'display "EX5_AT_BEGIN"',
      'stcurve, cif at(ifp=(5 20) pelnode=0)',
      'graph export "stcurve_ex5_cif_at.svg", replace',
      'display "EX5_AT12_BEGIN"',
      'stcurve, cif at1(ifp=5 pelnode=0) at2(ifp=20 pelnode=0)',
      'graph export "stcurve_ex5_cif_at12.svg", replace'
    ),
    data = "hypoxia"
  )

  expect_identical(res$status, 0L, info = res$output)

  expect_manual_plot_saved(res, "stcurve_ex5_cif_at.svg")
  expect_manual_plot_saved(res, "stcurve_ex5_cif_at12.svg")
})

test_that("ST manual 017 stcurve: Example 6 after stintreg and stintcox (cosmesis.dta)", {
  res <- run_manual_example(
    c(
      'use "cosmesis.dta", clear',
      'display "EX6_INTREG_BEGIN"',
      'stintreg i.treat, interval(ltime rtime) distribution(weibull)',
      'stcurve, survival at(treat=(0 1))',
      'graph export "stcurve_ex6_stintreg.svg", replace',
      'display "EX6_INTCOX_BEGIN"',
      'stintcox i.treat, interval(ltime rtime) favorspeed',
      'stcurve, survival at(treat=(0 1))',
      'graph export "stcurve_ex6_stintcox.svg", replace'
    ),
    data = "cosmesis"
  )

  expect_identical(res$status, 0L, info = res$output)

  ir <- manual_section(res, "EX6_INTREG_BEGIN", "EX6_INTCOX_BEGIN")
  expect_manual_output_match(ir, "Weibull PH regression")
  expect_manual_row_approx(ir, "Number of obs\\s*=", 94, tol = 0, label = "ex6 ir N")
  expect_manual_row_approx(ir, "Left-censored\\s*=", 5, tol = 0, label = "ex6 ir left")
  expect_manual_row_approx(ir, "Right-censored\\s*=", 38, tol = 0, label = "ex6 ir right")
  expect_manual_row_approx(ir, "Interval-cens\\.\\s*=", 51, tol = 0, label = "ex6 ir int")
  expect_manual_row_approx(ir, "LR chi2\\(1\\)\\s*=", 10.93, tol = 0.05, label = "ex6 ir LR chi2")
  expect_manual_row_approx(ir, "Log likelihood\\s*=", -143.19228, tol = 1e-2, label = "ex6 ir ll")
  expect_manual_row_approx(ir, "^\\s*Radio\\+Chemo\\s+", c(2.498526, 0.7069467, 3.24, 0.001, 1.434961, 4.350383), tol = 3e-3, label = "ex6 ir treat")
  expect_manual_row_approx(ir, "^\\s*_cons\\s+", c(0.0018503, 0.0013452, -8.66, 0.000, 0.000445, 0.007693), tol = 1e-4, label = "ex6 ir _cons")
  expect_manual_row_approx(ir, "^\\s*/ln_p\\s+", c(0.4785787, 0.1198973, 3.99, 0.000, 0.2435843, 0.713573), tol = 1e-3, label = "ex6 ir ln_p")
  expect_manual_row_approx(ir, "^\\s*p\\s+", c(1.613779, 0.1934877, 1.275814, 2.041272), tol = 2e-3, label = "ex6 ir p")
  expect_manual_row_approx(ir, "^\\s*1/p\\s+", c(0.6196635, 0.074296, 0.4898907, 0.7838134), tol = 1e-3, label = "ex6 ir 1/p")

  ic <- manual_section(res, "EX6_INTCOX_BEGIN")
  expect_manual_output_match(ic, "Interval-censored Cox regression")
  expect_manual_row_approx(ic, "Number of obs\\s*=", 94, tol = 0, label = "ex6 ic N")
  # favorspeed uses coarse EM/VCE tolerance (1e-4); HR tolerances unchanged.
  expect_manual_row_approx(ic, "Wald chi2\\(1\\)\\s*=", 8.34, tol = 0.28, label = "ex6 ic Wald")
  expect_manual_row_approx(ic, "Log likelihood\\s*=", -133.02071, tol = 0.05, label = "ex6 ic ll")
  expect_manual_row_approx(ic, "^\\s*Radio\\+Chemo\\s+", c(2.229089, 0.6188939, 2.89, 0.004, 1.293589, 3.841127), tol = c(1e-2, 1e-2, 5e-2, 1e-2, 1e-2, 3e-2), label = "ex6 ic treat")

  expect_manual_plot_saved(res, "stcurve_ex6_stintreg.svg")
  expect_manual_plot_saved(res, "stcurve_ex6_stintcox.svg")
  expect_manual_plots_distinct(res, c("stcurve_ex6_stintreg.svg", "stcurve_ex6_stintcox.svg"))
})

test_that("ST manual 017 stcurve: Example 7 after stmgintcox and r(322) error (aric.dta)", {
  res <- run_manual_example(
    c(
      'use "aric.dta", clear',
      'display "EX7_FIT_BEGIN"',
      'stmgintcox ("Diabetes": age i.male i.community i.race bmi glucose) ("Hypertension": age i.male i.community i.race sysbp diabp), id(id) event(event) interval(ltime rtime) nolog favorspeed',
      'display "EX7_P1_BEGIN"',
      'stcurve, survival',
      'graph export "stcurve_ex7_surv.svg", replace',
      'display "EX7_P2_BEGIN"',
      'stcurve, survival sepevents graph1opts(title("Diabetes")) graph2opts(title("Hypertension"))',
      'graph export "stcurve_ex7_sepevents.svg", replace',
      'display "EX7_P3_BEGIN"',
      'stcurve, surv at(community=(1(1)4)) event("Diabetes")',
      'graph export "stcurve_ex7_diabetes_comm.svg", replace',
      'display "EX7_ERR_BEGIN"',
      'capture noisily stcurve, surv at((p75) glucose) at((p50) glucose)',
      'display "RC=" _rc',
      'display "EX7_P4_BEGIN"',
      'stcurve, surv at((p75) glucose) at((p50) glucose) event(1)',
      'graph export "stcurve_ex7_diabetes_glu.svg", replace'
    ),
    data = "aric"
  )

  expect_identical(res$status, 0L, info = res$output)

  fit <- manual_section(res, "EX7_FIT_BEGIN", "EX7_P1_BEGIN")
  expect_manual_output_match(fit, "Marginal interval-censored Cox regression")
  expect_manual_row_approx(fit, "Number of events\\s*=", 2, tol = 0, label = "ex7 events")
  expect_manual_row_approx(fit, "Number of subjects\\s*=", 200, tol = 0, label = "ex7 subj")
  expect_manual_row_approx(fit, "Number of obs\\s*=", 400, tol = 0, label = "ex7 N")
  expect_manual_row_approx(fit, "Left-censored\\s*=", 47, tol = 0, label = "ex7 left")
  expect_manual_row_approx(fit, "Right-censored\\s*=", 240, tol = 0, label = "ex7 right")
  expect_manual_row_approx(fit, "Interval-cens\\.\\s*=", 113, tol = 0, label = "ex7 int")
  # favorspeed uses coarse EM/VCE tolerance (1e-4) & forward diffs; HR tolerances unchanged.
  expect_manual_row_approx(fit, "Wald chi2\\(16\\)\\s*=", 77.01, tol = 12, label = "ex7 Wald")
  expect_manual_row_approx(fit, "Log pseudolikelihood\\s*=", -272.76543, tol = 0.1, label = "ex7 ll")
  expect_manual_row_approx(fit, "^\\s*age\\s+", c(0.9693495, 0.0293552, -1.03, 0.304), occurrence = 1L, tol = c(5e-3, 5e-3, 2.5e-2, 1.5e-2), label = "ex7 d age")
  expect_manual_row_approx(fit, "^\\s*bmi\\s+", c(1.112781, 0.0314166, 3.79, 0.000), tol = c(5e-3, 5e-3, 0.2, 5e-3), label = "ex7 d bmi")
  expect_manual_row_approx(fit, "^\\s*glucose\\s+", c(1.141379, 0.0304922, 4.95, 0.000), tol = c(5e-3, 5e-3, 0.55, 5e-3), label = "ex7 d glucose")
  expect_manual_row_approx(fit, "^\\s*age\\s+", c(0.9945906, 0.0220662, -0.24, 0.807), occurrence = 2L, tol = c(5e-3, 5e-3, 2.5e-2, 2.5e-2), label = "ex7 h age")
  expect_manual_row_approx(fit, "^\\s*sysbp\\s+", c(1.072573, 0.0149785, 5.02, 0.000), tol = c(5e-3, 5e-3, 0.32, 5e-3), label = "ex7 h sysbp")
  expect_manual_row_approx(fit, "^\\s*diabp\\s+", c(1.025091, 0.0138294, 1.84, 0.066), tol = c(5e-3, 5e-3, 8e-2, 1.5e-2), label = "ex7 h diabp")

  err <- manual_section(res, "EX7_ERR_BEGIN", "EX7_P4_BEGIN")
  expect_manual_output_match(err, "variable glucose not found in list of covariates")
  expect_manual_num_approx(err, "RC", 322, tol = 0, label = "ex7 glucose rc")

  expect_manual_plot_saved(res, "stcurve_ex7_surv.svg")
  expect_manual_plot_saved(res, "stcurve_ex7_sepevents.svg")
  expect_manual_plot_saved(res, "stcurve_ex7_diabetes_comm.svg")
  expect_manual_plot_saved(res, "stcurve_ex7_diabetes_glu.svg")
})

test_that("ST manual 017 stcurve: Example 8 at(), atplot#opts(), and at((zero) _all) (drugtr.dta)", {
  res <- run_manual_example(
    c(
      'use "drugtr.dta", clear',
      'quietly stcox age drug',
      'display "EX8_P1_BEGIN"',
      'stcurve, survival at(age=(20(10)50) drug=1)',
      'graph export "stcurve_ex8_age.svg", replace',
      'display "EX8_P2_BEGIN"',
      'stcurve, survival at(age=(20(10)50) drug=1) atplot1opts(lpattern(dash)) atplot2opts(lwidth(thick))',
      'graph export "stcurve_ex8_age_styled.svg", replace',
      'display "EX8_P3_BEGIN"',
      'stcurve, survival at((zero) _all)',
      'graph export "stcurve_ex8_zero.svg", replace'
    ),
    data = "drugtr"
  )

  expect_identical(res$status, 0L, info = res$output)

  expect_manual_plot_saved(res, "stcurve_ex8_age.svg")
  expect_manual_plot_saved(res, "stcurve_ex8_age_styled.svg")
  expect_manual_plot_saved(res, "stcurve_ex8_zero.svg")
  expect_manual_plots_distinct(res, c("stcurve_ex8_age.svg", "stcurve_ex8_zero.svg"))
})
