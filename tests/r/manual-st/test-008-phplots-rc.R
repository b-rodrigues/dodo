# Stata 19 Survival Analysis Reference Manual — PH plots (right-censored)
# https://www.stata.com/manuals/stphplotsright-censored.pdf
#
# Worked examples:
# - Example 1: stphplot and stcoxkm on leukemia.dta (treatment1, adjusted, atbase, treatment2)
# - Example 2: estat phtest, detail + predict scaledsch + scatter/lfit (leukemia.dta)

test_that("ST manual 008 PH plots (right-censored): Example 1 stphplot and stcoxkm (leukemia.dta)", {
  res <- run_manual_example(
    c(
      'use "leukemia.dta", clear',
      'display "DESC_BEGIN"',
      'describe',
      'display "STSET_BEGIN"',
      'stset weeks, failure(relapse)',
      'display "FIG1_BEGIN"',
      'stphplot, by(treatment1)',
      'graph export "fig1_stphplot_t1.svg", replace',
      'display "FIG2_BEGIN"',
      'stcoxkm, by(treatment1) legend(pos(6) cols(2))',
      'graph export "fig2_stcoxkm_t1.svg", replace',
      'display "FIG3_BEGIN"',
      'stphplot, strata(treatment1) adjustfor(i.wbc3cat)',
      'graph export "fig3_stphplot_t1_adj.svg", replace',
      'display "FIG3B_BEGIN"',
      'stphplot, strata(treatment1) adjustfor(i.wbc3cat, atbase)',
      'graph export "fig3b_stphplot_t1_atbase.svg", replace',
      'display "FIG4_BEGIN"',
      'stphplot, by(treatment2)',
      'graph export "fig4_stphplot_t2.svg", replace',
      'display "FIG5_BEGIN"',
      'stcoxkm, by(treatment2) separate byopts(style(altleg))',
      'graph export "fig5_stcoxkm_t2_sep.svg", replace'
    ),
    data = "leukemia"
  )

  expect_identical(res$status, 0L, info = res$output)

  desc <- manual_section(res, "DESC_BEGIN", "STSET_BEGIN")
  expect_manual_output_match(desc, "Observations:\\s*42")
  expect_manual_output_match(desc, "Variables:\\s*8")

  st <- manual_section(res, "STSET_BEGIN", "FIG1_BEGIN")
  expect_manual_output_match(st, "42\\s+observations remaining")
  expect_manual_output_match(st, "30\\s+failures in single-record/single-failure data")
  expect_manual_output_match(st, "541\\s+total analysis time at risk and under observation")

  plots <- c(
    "fig1_stphplot_t1.svg",
    "fig2_stcoxkm_t1.svg",
    "fig3_stphplot_t1_adj.svg",
    "fig3b_stphplot_t1_atbase.svg",
    "fig4_stphplot_t2.svg",
    "fig5_stcoxkm_t2_sep.svg"
  )
  for (p in plots) expect_manual_plot_saved(res, p)
  expect_manual_plots_distinct(res, plots)
})

test_that("ST manual 008 PH plots (right-censored): Example 2 estat phtest and scaledsch (leukemia.dta)", {
  res <- run_manual_example(
    c(
      'use "leukemia.dta", clear',
      'stset weeks, failure(relapse)',
      'display "COX1_BEGIN"',
      'stcox i.treatment1 i.wbc3cat, nolog',
      'display "PH1_BEGIN"',
      'estat phtest, detail',
      'display "PH1_R df=" r(df) " chi2=" r(chi2) " p=" r(p)',
      'display "COX2_BEGIN"',
      'stcox i.treatment2 i.wbc3cat, nolog',
      'display "PH2_BEGIN"',
      'estat phtest, detail',
      'display "PH2_R df=" r(df) " chi2=" r(chi2) " p=" r(p)',
      'display "SCH_BEGIN"',
      'predict sch*, scaledsch',
      'scatter sch2 _t || lfit sch2 _t',
      'graph export "ex2_sch2_lfit.svg", replace'
    ),
    data = "leukemia"
  )

  expect_identical(res$status, 0L, info = res$output)

  cox1 <- manual_section(res, "COX1_BEGIN", "PH1_BEGIN")
  expect_manual_row_approx(cox1, "No\\. of subjects\\s*=", 42, tol = 0, label = "cox1 subjects")
  expect_manual_row_approx(cox1, "No\\. of failures\\s*=", 30, tol = 0, label = "cox1 failures")
  expect_manual_row_approx(cox1, "Time at risk\\s*=", 541, tol = 0, label = "cox1 time")
  expect_manual_row_approx(cox1, "LR chi2\\(3\\)\\s*=", 33.02, tol = 0.05, label = "cox1 LR chi2")
  expect_manual_row_approx(cox1, "Log likelihood\\s*=", -77.476905, tol = 1e-3, label = "cox1 ll")
  expect_manual_row_approx(cox1, "Prob > chi2\\s*=", 0.0000, tol = 1e-3, label = "cox1 p")
  expect_manual_row_approx(cox1, "^\\s*Drug A\\s+", c(0.2834551, 0.1229874, -2.91, 0.004, 0.1211042, 0.6634517), tol = 1e-3, label = "cox1 Drug A")
  expect_manual_row_approx(cox1, "^\\s*Moderate\\s+", c(3.637825, 2.201306, 2.13, 0.033, 1.111134, 11.91015), tol = 5e-3, label = "cox1 Moderate")
  expect_manual_row_approx(cox1, "^\\s*High\\s+", c(10.92214, 7.088783, 3.68, 0.000, 3.06093, 38.97284), tol = 1e-2, label = "cox1 High")

  ph1 <- manual_section(res, "PH1_BEGIN", "COX2_BEGIN")
  expect_manual_output_match(ph1, "Test of proportional-hazards assumption")
  expect_manual_output_match(ph1, "Time function:\\s*Analysis time")
  expect_manual_row_approx(ph1, "^\\s*1\\.treatment1\\s+", c(-0.07019, 0.15, 1, 0.6948), tol = 1e-2, label = "ph1 1.treatment1")
  expect_manual_row_approx(ph1, "^\\s*2\\.wbc3cat\\s+", c(-0.03223, 0.03, 1, 0.8650), tol = 1e-2, label = "ph1 2.wbc3cat")
  expect_manual_row_approx(ph1, "^\\s*3\\.wbc3cat\\s+", c(0.01682, 0.01, 1, 0.9237), tol = 1e-2, label = "ph1 3.wbc3cat")
  expect_manual_row_approx(ph1, "^\\s*Global test\\s+", c(0.33, 3, 0.9551), tol = 1e-2, label = "ph1 global")
  expect_manual_num_approx(ph1, "df", 3, tol = 0, label = "ph1 r(df)")
  expect_manual_num_approx(ph1, "chi2", 0.33, tol = 1e-2, label = "ph1 r(chi2)")
  expect_manual_num_approx(ph1, "p", 0.9551, tol = 5e-3, label = "ph1 r(p)")

  cox2 <- manual_section(res, "COX2_BEGIN", "PH2_BEGIN")
  expect_manual_row_approx(cox2, "LR chi2\\(3\\)\\s*=", 23.93, tol = 0.05, label = "cox2 LR chi2")
  expect_manual_row_approx(cox2, "Log likelihood\\s*=", -82.019053, tol = 1e-3, label = "cox2 ll")
  expect_manual_row_approx(cox2, "^\\s*Drug B\\s+", c(0.8483777, 0.3469054, -0.40, 0.688, 0.3806529, 1.890816), tol = 1e-3, label = "cox2 Drug B")
  expect_manual_row_approx(cox2, "^\\s*Moderate\\s+", c(3.409628, 2.050784, 2.04, 0.041, 1.048905, 11.08353), tol = 5e-3, label = "cox2 Moderate")
  expect_manual_row_approx(cox2, "^\\s*High\\s+", c(14.0562, 8.873693, 4.19, 0.000, 4.078529, 48.44314), tol = 2e-2, label = "cox2 High")

  ph2 <- manual_section(res, "PH2_BEGIN", "SCH_BEGIN")
  expect_manual_row_approx(ph2, "^\\s*1\\.treatment2\\s+", c(-0.51672, 10.19, 1, 0.0014), tol = 2e-2, label = "ph2 1.treatment2")
  expect_manual_row_approx(ph2, "^\\s*2\\.wbc3cat\\s+", c(-0.09860, 0.29, 1, 0.5903), tol = 1e-2, label = "ph2 2.wbc3cat")
  expect_manual_row_approx(ph2, "^\\s*3\\.wbc3cat\\s+", c(-0.03559, 0.04, 1, 0.8448), tol = 1e-2, label = "ph2 3.wbc3cat")
  expect_manual_row_approx(ph2, "^\\s*Global test\\s+", c(10.24, 3, 0.0166), tol = 2e-2, label = "ph2 global")
  expect_manual_num_approx(ph2, "df", 3, tol = 0, label = "ph2 r(df)")
  expect_manual_num_approx(ph2, "chi2", 10.24, tol = 2e-2, label = "ph2 r(chi2)")
  expect_manual_num_approx(ph2, "p", 0.0166, tol = 2e-3, label = "ph2 r(p)")

  expect_manual_plot_saved(res, "ex2_sch2_lfit.svg")
})
