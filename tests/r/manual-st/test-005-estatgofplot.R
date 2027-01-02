# Stata 19 Survival Analysis Reference Manual — estat gofplot
# https://www.stata.com/manuals/stestatgofplot.pdf
#
# Worked examples:
# - Example 1: Goodness-of-fit plots for a stratified Cox model (stan3.dta)
# - Example 2: Goodness-of-fit plots for interval-censored multiple-event data (aric.dta)

test_that("ST manual 005 estat gofplot: Example 1 stratified Cox model (stan3.dta)", {
  res <- run_manual_example(
    c(
      'use "stan3.dta", clear',
      'generate pgroup = year',
      'recode pgroup min/69=1 70/72=2 73/max=3',
      'display "EX1_FIT_BEGIN"',
      'stcox age posttran surg year, strata(pgroup) nolog',
      'display "EX1_P1_BEGIN"',
      'estat gofplot, stratify',
      'graph export "ex1_stratify.svg", replace',
      'display "EX1_P2_BEGIN"',
      'estat gofplot, stratify plot1opts(lpattern(dash))',
      'graph export "ex1_stratify_dash.svg", replace',
      'display "EX1_P3_BEGIN"',
      'estat gofplot, stratify separate',
      'graph export "ex1_stratify_sep.svg", replace',
      'display "EX1_P4_BEGIN"',
      'estat gofplot, stratify separate byopts(rows(1))',
      'graph export "ex1_stratify_sep_r1.svg", replace'
    ),
    data = "stan3"
  )

  expect_identical(res$status, 0L, info = res$output)

  fit <- manual_section(res, "EX1_FIT_BEGIN", "EX1_P1_BEGIN")
  expect_manual_output_match(fit, "Stratified Cox regression with Breslow method for ties")
  expect_manual_output_match(fit, "Strata variable:\\s*pgroup")
  expect_manual_row_approx(fit, "No\\. of subjects\\s*=", 103, tol = 0, label = "ex1 subjects")
  expect_manual_row_approx(fit, "Number of obs\\s*=", 172, tol = 0, label = "ex1 obs")
  expect_manual_row_approx(fit, "No\\. of failures\\s*=", 75, tol = 0, label = "ex1 failures")
  expect_manual_row_approx(fit, "Time at risk\\s*=", 31938.1, tol = 0.2, label = "ex1 time at risk")
  expect_manual_row_approx(fit, "LR chi2\\(4\\)\\s*=", 20.67, tol = 0.05, label = "ex1 LR chi2")
  expect_manual_row_approx(fit, "Log likelihood\\s*=", -213.35033, tol = 1e-3, label = "ex1 ll")
  expect_manual_row_approx(fit, "Prob > chi2\\s*=", 0.0004, tol = 1e-3, label = "ex1 p")
  expect_manual_row_approx(fit, "^\\s*age\\s+", c(1.027406, 0.0150188, 1.85, 0.064, 0.9983874, 1.057268), tol = 1e-3, label = "ex1 age")
  expect_manual_row_approx(fit, "^\\s*posttran\\s+", c(1.075476, 0.3354669, 0.23, 0.816, 0.583567, 1.982034), tol = 1e-3, label = "ex1 posttran")
  expect_manual_row_approx(fit, "^\\s*surgery\\s+", c(0.2222415, 0.1218386, -2.74, 0.006, 0.0758882, 0.6508429), tol = 1e-3, label = "ex1 surgery")
  expect_manual_row_approx(fit, "^\\s*year\\s+", c(0.5523966, 0.1132688, -2.89, 0.004, 0.3695832, 0.825638), tol = 1e-3, label = "ex1 year")

  expect_manual_plot_saved(res, "ex1_stratify.svg")
  expect_manual_plot_saved(res, "ex1_stratify_dash.svg")
  expect_manual_plot_saved(res, "ex1_stratify_sep.svg")
  expect_manual_plot_saved(res, "ex1_stratify_sep_r1.svg")
  expect_manual_plots_distinct(res, c("ex1_stratify.svg", "ex1_stratify_dash.svg", "ex1_stratify_sep.svg", "ex1_stratify_sep_r1.svg"))
})

test_that("ST manual 005 estat gofplot: Example 2 marginal interval-censored Cox (aric.dta)", {
  res <- run_manual_example(
    c(
      'use "aric.dta", clear',
      'display "EX2_FIT_BEGIN"',
      'stmgintcox age i.male i.community i.race bmi glucose sysbp diabp, id(id) event(event) interval(ltime rtime) nolog favorspeed',
      'display "EX2_P1_BEGIN"',
      'estat gofplot',
      'graph export "ex2_gof.svg", replace',
      'display "EX2_P2_BEGIN"',
      # Manual produces two separate graphs (one for Diabetes, one for Hypertension).
      'estat gofplot, sepevents',
      'graph export "ex2_sepevents.svg", replace',
      'display "EX2_P3_BEGIN"',
      'estat gofplot, events("Diabetes") by(community)',
      'graph export "ex2_diab_comm.svg", replace',
      'display "EX2_P4_BEGIN"',
      'estat gofplot, events("Diabetes") by(community) separate',
      'graph export "ex2_diab_comm_sep.svg", replace'
    ),
    data = "aric"
  )

  expect_identical(res$status, 0L, info = res$output)

  fit <- manual_section(res, "EX2_FIT_BEGIN", "EX2_P1_BEGIN")
  expect_manual_output_match(fit, "Marginal interval-censored Cox regression")
  expect_manual_row_approx(fit, "Number of events\\s*=", 2, tol = 0, label = "ex2 events")
  expect_manual_row_approx(fit, "Number of subjects\\s*=", 200, tol = 0, label = "ex2 subjects")
  expect_manual_row_approx(fit, "Number of obs\\s*=", 400, tol = 0, label = "ex2 obs")
  expect_manual_row_approx(fit, "Uncensored\\s*=", 0, tol = 0, label = "ex2 uncensored")
  expect_manual_row_approx(fit, "Left-censored\\s*=", 47, tol = 0, label = "ex2 left")
  expect_manual_row_approx(fit, "Right-censored\\s*=", 240, tol = 0, label = "ex2 right")
  expect_manual_row_approx(fit, "Interval-cens\\.\\s*=", 113, tol = 0, label = "ex2 interval")
  # favorspeed uses coarse EM/VCE tolerance (1e-4) & forward diffs; HR tolerances unchanged.
  expect_manual_row_approx(fit, "Wald chi2\\(20\\)\\s*=", 84.36, tol = 7, label = "ex2 Wald")
  expect_manual_row_approx(fit, "Log pseudolikelihood\\s*=", -270.83984, tol = 0.05, label = "ex2 ll")
  expect_manual_row_approx(fit, "Prob > chi2\\s*=", 0.0000, tol = 1e-3, label = "ex2 p")

  # Diabetes equation (occurrence 1)
  expect_manual_row_approx(fit, "^\\s*age\\s+", c(0.9552606, 0.0295589, -1.48, 0.139, 0.8990481, 1.014988), tol = c(5e-3, 5e-3, 2.5e-2, 8e-3, 5e-3, 5e-3), occurrence = 1L, label = "ex2 diab age")
  expect_manual_row_approx(fit, "^\\s*Yes\\s+", c(0.8084224, 0.2400335, -0.72, 0.474, 0.451755, 1.446684), tol = c(5e-3, 2.5e-2, 7e-2, 4.5e-2, 2.6e-2, 8.5e-2), occurrence = 1L, label = "ex2 diab male")
  expect_manual_row_approx(fit, "^\\s*Jackson\\s+", c(1.597828, 0.6069935, 1.23, 0.217, 0.7588748, 3.364265), tol = c(1e-2, 5.5e-2, 0.1, 4.2e-2, 5e-2, 0.22), occurrence = 1L, label = "ex2 diab Jackson")
  expect_manual_row_approx(fit, "^\\s*Minneapolis\\s+", c(1.028054, 0.342976, 0.08, 0.934, 0.5346148, 1.976929), tol = c(5e-3, 7.5e-2, 1.5e-2, 1.5e-2, 7e-2, 0.29), occurrence = 1L, label = "ex2 diab Minneapolis")
  expect_manual_row_approx(fit, "^\\s*Washington\\s+", c(1.407869, 0.5192024, 0.93, 0.354, 0.6833627, 2.900504), tol = c(1e-2, 0.12, 0.18, 0.1, 0.11, 0.5), occurrence = 1L, label = "ex2 diab Washington")
  expect_manual_row_approx(fit, "^\\s*White\\s+", c(0.4289702, 0.1273669, -2.85, 0.004, 0.2397145, 0.7676444), tol = c(5e-3, 2.5e-2, 0.42, 1.5e-2, 2.5e-2, 8e-2), occurrence = 1L, label = "ex2 diab White")
  expect_manual_row_approx(fit, "^\\s*bmi\\s+", c(1.116579, 0.034187, 3.60, 0.000, 1.051545, 1.185636), tol = c(5e-3, 5e-3, 0.12, 5e-3, 5e-3, 5e-3), occurrence = 1L, label = "ex2 diab bmi")
  expect_manual_row_approx(fit, "^\\s*glucose\\s+", c(1.139753, 0.0303702, 4.91, 0.000, 1.081756, 1.200859), tol = c(5e-3, 5e-3, 0.55, 5e-3, 7e-3, 8e-3), occurrence = 1L, label = "ex2 diab glucose")
  expect_manual_row_approx(fit, "^\\s*sysbp\\s+", c(1.020295, 0.0122308, 1.68, 0.094, 0.9966021, 1.04455), tol = c(5e-3, 5e-3, 7e-2, 1.5e-2, 5e-3, 5e-3), occurrence = 1L, label = "ex2 diab sysbp")
  expect_manual_row_approx(fit, "^\\s*diabp\\s+", c(0.9928634, 0.0127512, -0.56, 0.577, 0.9681835, 1.018172), tol = c(5e-3, 5e-3, 1.5e-2, 8e-3, 5e-3, 5e-3), occurrence = 1L, label = "ex2 diab diabp")

  # Hypertension equation (occurrence 2)
  expect_manual_row_approx(fit, "^\\s*age\\s+", c(0.9950085, 0.0225503, -0.22, 0.825, 0.9517779, 1.040203), tol = c(5e-3, 5e-3, 2.5e-2, 2e-2, 5e-3, 5e-3), occurrence = 2L, label = "ex2 hyp age")
  expect_manual_row_approx(fit, "^\\s*Yes\\s+", c(0.6671401, 0.1599892, -1.69, 0.091, 0.4169533, 1.067448), tol = c(5e-3, 8e-3, 8e-2, 1.8e-2, 1e-2, 2.5e-2), occurrence = 2L, label = "ex2 hyp male")
  expect_manual_row_approx(fit, "^\\s*Jackson\\s+", c(0.6085406, 0.1953944, -1.55, 0.122, 0.3243246, 1.141824), tol = c(5e-3, 2.5e-2, 0.18, 4.5e-2, 2.5e-2, 8.5e-2), occurrence = 2L, label = "ex2 hyp Jackson")
  expect_manual_row_approx(fit, "^\\s*Minneapolis\\s+", c(0.9040647, 0.2719638, -0.34, 0.737, 0.5013468, 1.630275), tol = c(5e-3, 8.5e-2, 9e-2, 6.5e-2, 8.5e-2, 0.32), occurrence = 2L, label = "ex2 hyp Minneapolis")
  expect_manual_row_approx(fit, "^\\s*Washington\\s+", c(0.674088, 0.2085739, -1.27, 0.202, 0.3675707, 1.23621), tol = c(5e-3, 5.5e-2, 0.25, 0.11, 5.5e-2, 0.2), occurrence = 2L, label = "ex2 hyp Washington")
  expect_manual_row_approx(fit, "^\\s*White\\s+", c(1.261355, 0.425064, 0.69, 0.491, 0.6516152, 2.441652), tol = c(1e-2, 0.12, 0.16, 0.1, 0.11, 0.5), occurrence = 2L, label = "ex2 hyp White")
  expect_manual_row_approx(fit, "^\\s*bmi\\s+", c(1.012196, 0.0195117, 0.63, 0.529, 0.9746672, 1.05117), tol = c(5e-3, 5e-3, 2.5e-2, 1.8e-2, 5e-3, 5e-3), occurrence = 2L, label = "ex2 hyp bmi")
  expect_manual_row_approx(fit, "^\\s*glucose\\s+", c(0.989899, 0.0101396, -0.99, 0.322, 0.9702238, 1.009973), tol = 5e-3, occurrence = 2L, label = "ex2 hyp glucose")
  expect_manual_row_approx(fit, "^\\s*sysbp\\s+", c(1.075011, 0.0162901, 4.77, 0.000, 1.043553, 1.107418), tol = c(5e-3, 5e-3, 0.25, 5e-3, 5e-3, 5e-3), occurrence = 2L, label = "ex2 hyp sysbp")
  expect_manual_row_approx(fit, "^\\s*diabp\\s+", c(1.025533, 0.0134835, 1.92, 0.055, 0.9994433, 1.052303), tol = c(5e-3, 5e-3, 9e-2, 1.5e-2, 5e-3, 5e-3), occurrence = 2L, label = "ex2 hyp diabp")

  expect_manual_plot_saved(res, "ex2_gof.svg")
  expect_manual_plot_saved(res, "ex2_sepevents.svg")
  expect_manual_plot_saved(res, "ex2_diab_comm.svg")
  expect_manual_plot_saved(res, "ex2_diab_comm_sep.svg")
  expect_manual_plots_distinct(res, c("ex2_gof.svg", "ex2_sepevents.svg", "ex2_diab_comm.svg", "ex2_diab_comm_sep.svg"))
})
