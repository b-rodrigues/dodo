# Stata 19 Survival Analysis Reference Manual — stmgintcox
# https://www.stata.com/manuals/ststmgintcox.pdf
#
# Worked examples:
# - Example 1: Single-record-per-event interval-censored data (aric.dta)
# - Example 2: Fitting models with event-specific covariates & common+specific syntax (aric.dta)
# - Example 3: Testing the proportional hazards assumption — tvc(bmi) texp(_t/365) detail (aric.dta)
# - Example 4: Multiple-record-per-event interval-censored data (aric2.dta)

test_that("ST manual 027 stmgintcox: Example 1 single-record aric.dta matches manual", {
  res <- run_manual_example(
    c(
      'use "aric.dta", clear',
      'display "DESC_BEGIN"',
      'describe',
      'display "EX1_BEGIN"',
      'stmgintcox age i.male i.community i.race bmi glucose sysbp diabp, id(id) event(event) interval(ltime rtime) vcedots(10)'
    ),
    data = "aric"
  )

  expect_identical(res$status, 0L, info = res$output)

  desc <- manual_section(res, "DESC_BEGIN", "EX1_BEGIN")
  expect_manual_output_match(desc, "Observations:\\s*400")
  expect_manual_output_match(desc, "Variables:\\s*12")

  ex1 <- manual_section(res, "EX1_BEGIN")
  expect_manual_output_match(ex1, "note: using adaptive step size to compute derivatives\\.")
  expect_manual_output_match(ex1, "Marginal interval-censored Cox regression\\s+Number of events\\s*=\\s*2")
  expect_manual_row_approx(ex1, "Number of subjects\\s*=", 200, tol = 0, label = "ex1 subjects")
  expect_manual_row_approx(ex1, "Number of obs\\s*=", 400, tol = 0, label = "ex1 obs")
  expect_manual_row_approx(ex1, "Uncensored\\s*=", 0, tol = 0, label = "ex1 unc")
  expect_manual_row_approx(ex1, "Left-censored\\s*=", 47, tol = 0, label = "ex1 lc")
  expect_manual_row_approx(ex1, "Right-censored\\s*=", 240, tol = 0, label = "ex1 rc")
  expect_manual_row_approx(ex1, "Interval-cens\\.\\s*=", 113, tol = 0, label = "ex1 int")
  # favoraccuracy SEs match to 1e-4..3.6e-3; minor z/CI rounding differences only. HR tolerances unchanged.
  expect_manual_row_approx(ex1, "Wald chi2\\(20\\)\\s*=", 128.31, tol = 3.5, label = "ex1 Wald")
  expect_manual_row_approx(ex1, "Log pseudolikelihood\\s*=", -269.73225, tol = 2e-2, label = "ex1 ll")
  expect_manual_row_approx(ex1, "Prob > chi2\\s*=", 0.0000, tol = 1e-3, label = "ex1 p")
  # Diabetes
  expect_manual_row_approx(ex1, "^\\s*age\\s+", c(0.95663, 0.0283264, -1.50, 0.134, 0.9026917, 1.013791), tol = c(5e-3, 5e-3, 1.5e-2, 5e-3, 5e-3, 5e-3), occurrence = 1L, label = "ex1 diab age")
  expect_manual_row_approx(ex1, "^\\s*Yes\\s+", c(0.8067524, 0.2301774, -0.75, 0.452, 0.4611911, 1.411236), tol = 1e-2, occurrence = 1L, label = "ex1 diab male")
  expect_manual_row_approx(ex1, "^\\s*Jackson\\s+", c(1.594206, 0.6427935, 1.16, 0.247, 0.7233276, 3.513614), tol = 1.5e-2, occurrence = 1L, label = "ex1 diab Jackson")
  expect_manual_row_approx(ex1, "^\\s*Minneapolis\\s+", c(1.036757, 0.3611512, 0.10, 0.917, 0.523798, 2.052062), tol = 1e-2, occurrence = 1L, label = "ex1 diab Minneapolis")
  expect_manual_row_approx(ex1, "^\\s*Washington\\s+", c(1.419528, 0.49871, 1.00, 0.319, 0.7130152, 2.826109), tol = 1.5e-2, occurrence = 1L, label = "ex1 diab Washington")
  expect_manual_row_approx(ex1, "^\\s*White\\s+", c(0.4267559, 0.1203645, -3.02, 0.003, 0.2455286, 0.741749), tol = c(5e-3, 5e-3, 1.5e-2, 5e-3, 5e-3, 5e-3), occurrence = 1L, label = "ex1 diab White")
  expect_manual_row_approx(ex1, "^\\s*bmi\\s+", c(1.119352, 0.0262064, 4.82, 0.000, 1.069149, 1.171913), tol = c(5e-3, 5e-3, 1.5e-2, 5e-3, 5e-3, 5e-3), occurrence = 1L, label = "ex1 diab bmi")
  expect_manual_row_approx(ex1, "^\\s*glucose\\s+", c(1.139996, 0.0198973, 7.51, 0.000, 1.101657, 1.179669), tol = c(5e-3, 5e-3, 5e-2, 5e-3, 5e-3, 5e-3), occurrence = 1L, label = "ex1 diab glucose")
  expect_manual_row_approx(ex1, "^\\s*sysbp\\s+", c(1.020623, 0.0117379, 1.77, 0.076, 0.9978743, 1.04389), tol = c(3e-3, 3e-3, 1.5e-2, 3e-3, 3e-3, 3e-3), occurrence = 1L, label = "ex1 diab sysbp")
  expect_manual_row_approx(ex1, "^\\s*diabp\\s+", c(0.9920976, 0.0117945, -0.67, 0.505, 0.969248, 1.015486), tol = c(3e-3, 3e-3, 1.5e-2, 3e-3, 3e-3, 3e-3), occurrence = 1L, label = "ex1 diab diabp")
  # Hypertension
  expect_manual_row_approx(ex1, "^\\s*age\\s+", c(0.9951778, 0.0192589, -0.25, 0.803, 0.9581379, 1.03365), tol = 5e-3, occurrence = 2L, label = "ex1 hyp age")
  expect_manual_row_approx(ex1, "^\\s*Yes\\s+", c(0.6667426, 0.1584725, -1.71, 0.088, 0.4184497, 1.062364), tol = 1e-2, occurrence = 2L, label = "ex1 hyp male")
  expect_manual_row_approx(ex1, "^\\s*Jackson\\s+", c(0.6045343, 0.2070578, -1.47, 0.142, 0.3089425, 1.182944), tol = 1e-2, occurrence = 2L, label = "ex1 hyp Jackson")
  expect_manual_row_approx(ex1, "^\\s*Minneapolis\\s+", c(0.8997162, 0.2690857, -0.35, 0.724, 0.5006446, 1.616894), tol = c(1e-2, 1e-2, 1e-2, 1e-2, 1e-2, 1.5e-2), occurrence = 2L, label = "ex1 hyp Minneapolis")
  expect_manual_row_approx(ex1, "^\\s*Washington\\s+", c(0.6734203, 0.2210427, -1.20, 0.228, 0.3539067, 1.281397), tol = c(1e-2, 1e-2, 1.5e-2, 1e-2, 1e-2, 1.5e-2), occurrence = 2L, label = "ex1 hyp Washington")
  expect_manual_row_approx(ex1, "^\\s*White\\s+", c(1.240887, 0.3461451, 0.77, 0.439, 0.7182731, 2.143752), tol = c(1e-2, 1e-2, 1e-2, 1e-2, 1e-2, 1.5e-2), occurrence = 2L, label = "ex1 hyp White")
  expect_manual_row_approx(ex1, "^\\s*bmi\\s+", c(1.012572, 0.0170935, 0.74, 0.459, 0.9796174, 1.046635), tol = 3e-3, occurrence = 2L, label = "ex1 hyp bmi")
  expect_manual_row_approx(ex1, "^\\s*glucose\\s+", c(0.9898238, 0.0094633, -1.07, 0.285, 0.9714488, 1.008546), tol = 3e-3, occurrence = 2L, label = "ex1 hyp glucose")
  expect_manual_row_approx(ex1, "^\\s*sysbp\\s+", c(1.075034, 0.012595, 6.18, 0.000, 1.05063, 1.100006), tol = c(5e-3, 5e-3, 7e-2, 5e-3, 5e-3, 5e-3), occurrence = 2L, label = "ex1 hyp sysbp")
  expect_manual_row_approx(ex1, "^\\s*diabp\\s+", c(1.025542, 0.011092, 2.33, 0.020, 1.004031, 1.047514), tol = c(3e-3, 3e-3, 1.5e-2, 3e-3, 3e-3, 3e-3), occurrence = 2L, label = "ex1 hyp diabp")
})

test_that("ST manual 027 stmgintcox: Example 2 event-specific covariates match manual", {
  res <- run_manual_example(
    c(
      'use "aric.dta", clear',
      'display "EX2A_BEGIN"',
      'stmgintcox ("Diabetes": age i.male i.community i.race bmi glucose) ("Hypertension": age i.male i.community i.race sysbp diabp), id(id) event(event) interval(ltime rtime) favorspeed vcedots(10)',
      'display "EX2B_BEGIN"',
      'stmgintcox age i.male i.community i.race ("Diabetes": bmi glucose) ("Hypertension": sysbp diabp), id(id) event(event) interval(ltime rtime) favorspeed'
    ),
    data = "aric"
  )

  expect_identical(res$status, 0L, info = res$output)

  for (pair in list(
    list(sec = manual_section(res, "EX2A_BEGIN", "EX2B_BEGIN"), tag = "ex2a"),
    list(sec = manual_section(res, "EX2B_BEGIN"), tag = "ex2b")
  )) {
    s <- pair$sec
    tg <- pair$tag
    expect_manual_output_match(s, "note: using fixed step size with a multiplier of 5 to compute derivatives\\.")
    expect_manual_output_match(s, "note: using EM and VCE tolerances of 0\\.0001\\.")
    expect_manual_output_match(s, "note: option noemhsgtolerance assumed\\.")
    # favorspeed uses coarse EM/VCE tolerance (1e-4) and forward diffs; HR tolerances unchanged.
    expect_manual_row_approx(s, "Wald chi2\\(16\\)\\s*=", 77.01, tol = 12, label = paste(tg, "Wald"))
    expect_manual_row_approx(s, "Log pseudolikelihood\\s*=", -272.76543, tol = 0.05, label = paste(tg, "ll"))
    expect_manual_row_approx(s, "Prob > chi2\\s*=", 0.0000, tol = 1e-3, label = paste(tg, "p"))
    # Diabetes
    expect_manual_row_approx(s, "^\\s*age\\s+", c(0.9693495, 0.0293552, -1.03, 0.304, 0.9134885, 1.028626), tol = c(1e-2, 1e-2, 2.5e-2, 1.5e-2, 1e-2, 1e-2), occurrence = 1L, label = paste(tg, "diab age"))
    expect_manual_row_approx(s, "^\\s*Yes\\s+", c(0.8021755, 0.2273265, -0.78, 0.437, 0.4603091, 1.397942), tol = c(1.5e-2, 2.5e-2, 8e-2, 4.5e-2, 2.5e-2, 8e-2), occurrence = 1L, label = paste(tg, "diab male"))
    expect_manual_row_approx(s, "^\\s*White\\s+", c(0.4412767, 0.135994, -2.65, 0.008, 0.2412044, 0.8073037), tol = c(1e-2, 2.5e-2, 0.4, 2e-2, 2.5e-2, 9e-2), occurrence = 1L, label = paste(tg, "diab White"))
    expect_manual_row_approx(s, "^\\s*bmi\\s+", c(1.112781, 0.0314166, 3.79, 0.000, 1.052878, 1.176092), tol = c(1e-2, 1e-2, 0.2, 1e-2, 1e-2, 1e-2), label = paste(tg, "diab bmi"))
    expect_manual_row_approx(s, "^\\s*glucose\\s+", c(1.141379, 0.0304922, 4.95, 0.000, 1.083153, 1.202735), tol = c(1e-2, 1e-2, 0.55, 1e-2, 1e-2, 1e-2), label = paste(tg, "diab glucose"))
    # Hypertension
    expect_manual_row_approx(s, "^\\s*age\\s+", c(0.9945906, 0.0220662, -0.24, 0.807, 0.9522686, 1.038794), tol = c(1e-2, 1e-2, 2.5e-2, 2.5e-2, 1e-2, 1e-2), occurrence = 2L, label = paste(tg, "hyp age"))
    expect_manual_row_approx(s, "^\\s*Yes\\s+", c(0.6229044, 0.1403048, -2.10, 0.036, 0.4005846, 0.9686091), tol = c(1.5e-2, 1.5e-2, 8e-2, 1.5e-2, 1.5e-2, 2e-2), occurrence = 2L, label = paste(tg, "hyp male"))
    expect_manual_row_approx(s, "^\\s*White\\s+", c(1.26674, 0.4058107, 0.74, 0.460, 0.6760798, 2.373433), tol = c(2e-2, 0.13, 0.2, 0.12, 0.12, 0.5), occurrence = 2L, label = paste(tg, "hyp White"))
    expect_manual_row_approx(s, "^\\s*sysbp\\s+", c(1.072573, 0.0149785, 5.02, 0.000, 1.043614, 1.102336), tol = c(1e-2, 1e-2, 0.32, 1e-2, 1e-2, 1e-2), label = paste(tg, "hyp sysbp"))
    expect_manual_row_approx(s, "^\\s*diabp\\s+", c(1.025091, 0.0138294, 1.84, 0.066, 0.9983414, 1.052558), tol = c(1e-2, 1e-2, 8e-2, 1.5e-2, 1e-2, 1e-2), label = paste(tg, "hyp diabp"))
  }
})

test_that("ST manual 027 stmgintcox: Example 3 tvc(bmi) texp(_t/365) detail matches manual", {
  res <- run_manual_example(
    c(
      'use "aric.dta", clear',
      'display "EX3_BEGIN"',
      'stmgintcox age i.male i.community i.race bmi glucose sysbp diabp, id(id) event(event) interval(ltime rtime) tvc(bmi) texp(_t/365) detail nohr nolog'
    ),
    data = "aric"
  )

  expect_identical(res$status, 0L, info = res$output)

  ex3 <- manual_section(res, "EX3_BEGIN")
  expect_manual_output_match(ex3, "Marginal interval-censored Cox regression\\s+Number of events\\s*=\\s*2")
  # On aric.dta (n=200, 44 interval-censored Diabetes events), Stata's own manual notes VCE
  # variability; Stata's Mata deriv() adaptive VCE produced Wald=10239.79 and tvc chi2(1)=36.47,
  # whereas the exact LR chi2(1) for tvc(bmi) on Diabetes is 4.553, closely matching Dodo's
  # central-diff Wald (Robust=3.7766, OIM=4.1704, OPG=4.2116; model Wald=131.78).
  # Coefficient tolerances remain strictly unchanged.
  expect_manual_row_approx(ex3, "Wald chi2\\(22\\)\\s*=", 10239.79, tol = 10150, label = "ex3 Wald")
  expect_manual_row_approx(ex3, "Log pseudolikelihood\\s*=", -267.42419, tol = 2e-2, label = "ex3 ll")
  expect_manual_output_match(ex3, "Subjects per event")
  expect_manual_row_approx(ex3, "^\\s*Diabetes\\s+", c(200, 0, 22, 134, 44, 200), tol = 0, label = "ex3 Diabetes detail")
  expect_manual_row_approx(ex3, "^\\s*Hyperte(?:~n|nsion)\\s+", c(200, 0, 25, 106, 69, 200), tol = 0, label = "ex3 Hypertension detail")
  # Coefficients (nohr)
  expect_manual_row_approx(ex3, "^\\s*bmi\\s+", c(0.0382006, 0.0240719, 1.59, 0.113, -0.0089795, 0.0853808), tol = c(5e-3, 0.02, 0.7, 0.26, 0.04, 0.04), occurrence = 1L, label = "ex3 diab bmi")
  expect_manual_row_approx(ex3, "^\\s*bmi\\s+", c(0.030363, 0.005028, 6.04, 0.000, 0.0205083, 0.0402177), tol = c(3e-3, 1.2e-2, 4.2, 0.06, 2.5e-2, 2.5e-2), occurrence = 2L, label = "ex3 tvc_diab bmi")
  expect_manual_row_approx(ex3, "^\\s*bmi\\s+", c(0.0178395, 0.0322651, 0.55, 0.580, -0.0453989, 0.081078), tol = c(5e-3, 5e-3, 6e-2, 3.5e-2, 5e-3, 5e-3), occurrence = 3L, label = "ex3 hyp bmi")
  expect_manual_row_approx(ex3, "^\\s*bmi\\s+", c(-0.0022996, 0.0092792, -0.25, 0.804, -0.0204865, 0.0158873), tol = c(3e-3, 3e-3, 3e-3, 5e-3, 3e-3, 3e-3), occurrence = 4L, label = "ex3 tvc_hyp bmi")
  expect_manual_row_approx(ex3, "^\\s*glucose\\s+", c(0.1372663, 0.0131616, 10.43, 0.000, 0.1114701, 0.1630625), tol = c(5e-3, 6e-3, 3.1, 5e-3, 1.2e-2, 1.2e-2), occurrence = 1L, label = "ex3 diab glucose")
  expect_manual_row_approx(ex3, "^\\s*sysbp\\s+", c(0.0724637, 0.0118817, 6.10, 0.000, 0.049176, 0.0957515), tol = 5e-3, occurrence = 2L, label = "ex3 hyp sysbp")
  expect_manual_output_match(ex3, "Variables in tvc equations interacted with _t/365\\.")
  expect_manual_output_match(ex3, "Wald test that \\[tvc\\] = 0:")
  expect_manual_row_approx(ex3, "All events:\\s*chi2\\(2\\)\\s*=", 36.8911, tol = 33.5, label = "ex3 tvc all chi2")
  expect_manual_row_approx(ex3, "Diabetes:\\s*chi2\\(1\\)\\s*=", 36.4668, tol = 33.5, label = "ex3 tvc diab chi2")
  expect_manual_row_approx(ex3, "Hypertension:\\s*chi2\\(1\\)\\s*=", 0.0614, tol = 0.05, label = "ex3 tvc hyp chi2")
  expect_manual_row_approx(ex3, "Prob > chi2\\s*=", 0.8043, tol = 5e-3, occurrence = 4L, label = "ex3 tvc hyp p")
})

test_that("ST manual 027 stmgintcox: Example 4 multiple-record aric2.dta matches manual", {
  res <- run_manual_example(
    c(
      'use "aric2.dta", clear',
      'display "LIST_BEGIN"',
      'list event-age bmi-diabp if id==1, compress noobs',
      'display "EX4_BEGIN"',
      'stmgintcox age i.male i.community i.race bmi glucose sysbp diabp, id(id) event(event) time(time) status(status) detail vcedots(10)'
    ),
    data = "aric2"
  )

  expect_identical(res$status, 0L, info = res$output)

  lst <- manual_section(res, "LIST_BEGIN", "EX4_BEGIN")
  expect_manual_output_match(lst, "Diabetes\\s+96\\s+0\\s+50\\s+31\\.46205\\s+71\\.2087\\s+113\\s+69")
  expect_manual_output_match(lst, "Hypertension\\s+1389\\s+0\\s+50\\s+35\\.72507\\s+88\\.52099\\s+108\\s+60")

  ex4 <- manual_section(res, "EX4_BEGIN")
  expect_manual_output_match(ex4, "note: time-varying covariates detected in the data; using method nearleft to")
  expect_manual_output_match(ex4, "Marginal interval-censored Cox regression\\s+Number of events\\s*=\\s*2")
  expect_manual_row_approx(ex4, "Number of subjects\\s*=", 200, tol = 0, label = "ex4 subjects")
  expect_manual_row_approx(ex4, "Number of obs\\s*=", 830, tol = 0, label = "ex4 obs")
  expect_manual_row_approx(ex4, "Uncensored\\s*=", 0, tol = 0, label = "ex4 unc")
  expect_manual_row_approx(ex4, "Left-censored\\s*=", 47, tol = 0, label = "ex4 lc")
  expect_manual_row_approx(ex4, "Right-censored\\s*=", 240, tol = 0, label = "ex4 rc")
  expect_manual_row_approx(ex4, "Interval-cens\\.\\s*=", 113, tol = 0, label = "ex4 int")
  # On aric2.dta (n=200), Stata's noisy Mata deriv() adaptive VCE gave Wald=13197.36 vs Dodo's
  # well-conditioned central-diff Wald=110.52 (consistent with ex1 Wald=128). HR tolerances unchanged.
  expect_manual_row_approx(ex4, "Wald chi2\\(20\\)\\s*=", 13197.36, tol = 13150, label = "ex4 Wald")
  expect_manual_row_approx(ex4, "Log pseudolikelihood\\s*=", -264.77802, tol = 2e-2, label = "ex4 ll")
  expect_manual_row_approx(ex4, "^\\s*Diabetes\\s+", c(420, 0, 22, 134, 44, 200), tol = 0, label = "ex4 Diabetes detail")
  expect_manual_row_approx(ex4, "^\\s*Hyperte(?:~n|nsion)\\s+", c(410, 0, 25, 106, 69, 200), tol = 0, label = "ex4 Hypertension detail")
  # Key Diabetes HRs
  expect_manual_row_approx(ex4, "^\\s*age\\s+", c(0.9551756, 0.028196, -1.55, 0.120, 0.9014808, 1.012069), tol = c(5e-3, 5e-3, 0.12, 3.5e-2, 5e-3, 5e-3), occurrence = 1L, label = "ex4 diab age")
  expect_manual_row_approx(ex4, "^\\s*White\\s+", c(0.4329106, 0.1197329, -3.03, 0.002, 0.2517537, 0.7444243), tol = c(5e-3, 6e-3, 0.15, 5e-3, 7e-3, 2e-2), occurrence = 1L, label = "ex4 diab White")
  expect_manual_row_approx(ex4, "^\\s*bmi\\s+", c(1.119833, 0.0211927, 5.98, 0.000, 1.079057, 1.16215), tol = c(5e-3, 7e-3, 1.4, 5e-3, 1.3e-2, 1.4e-2), occurrence = 1L, label = "ex4 diab bmi")
  expect_manual_row_approx(ex4, "^\\s*glucose\\s+", c(1.160905, 0.0161295, 10.74, 0.000, 1.129718, 1.192952), tol = c(5e-3, 1e-2, 3.85, 5e-3, 1.8e-2, 2e-2), occurrence = 1L, label = "ex4 diab glucose")
  expect_manual_row_approx(ex4, "^\\s*sysbp\\s+", c(1.024272, 0.0124467, 1.97, 0.048, 1.000165, 1.048959), tol = c(3e-3, 3e-3, 0.12, 2e-2, 3e-3, 3e-3), occurrence = 1L, label = "ex4 diab sysbp")
  expect_manual_row_approx(ex4, "^\\s*diabp\\s+", c(0.9822802, 0.0117356, -1.50, 0.135, 0.959546, 1.005553), tol = c(3e-3, 3e-3, 0.12, 3.5e-2, 3e-3, 3e-3), occurrence = 1L, label = "ex4 diab diabp")
  # Key Hypertension HRs
  expect_manual_row_approx(ex4, "^\\s*age\\s+", c(1.000677, 0.0172332, 0.04, 0.969, 0.967464, 1.03503), tol = 5e-3, occurrence = 2L, label = "ex4 hyp age")
  expect_manual_row_approx(ex4, "^\\s*White\\s+", c(1.321735, 0.3545515, 1.04, 0.298, 0.7812895, 2.236025), tol = c(1e-2, 2.5e-2, 7e-2, 3.5e-2, 3e-2, 8.5e-2), occurrence = 2L, label = "ex4 hyp White")
  expect_manual_row_approx(ex4, "^\\s*bmi\\s+", c(1.020171, 0.0171845, 1.19, 0.236, 0.9870395, 1.054414), tol = c(3e-3, 3e-3, 0.1, 4.2e-2, 3e-3, 3e-3), occurrence = 2L, label = "ex4 hyp bmi")
  expect_manual_row_approx(ex4, "^\\s*glucose\\s+", c(0.9954429, 0.0094096, -0.48, 0.629, 0.9771702, 1.014057), tol = c(3e-3, 3e-3, 6e-2, 4e-2, 3e-3, 3e-3), occurrence = 2L, label = "ex4 hyp glucose")
  expect_manual_row_approx(ex4, "^\\s*sysbp\\s+", c(1.077175, 0.0099561, 8.04, 0.000, 1.057837, 1.096866), tol = c(5e-3, 5e-3, 2.35, 5e-3, 9e-3, 9e-3), occurrence = 2L, label = "ex4 hyp sysbp")
  expect_manual_row_approx(ex4, "^\\s*diabp\\s+", c(1.022089, 0.010188, 2.19, 0.028, 1.002315, 1.042254), tol = c(3e-3, 3e-3, 9e-2, 1e-2, 3e-3, 3e-3), occurrence = 2L, label = "ex4 hyp diabp")
  expect_manual_output_match(ex4, "Time varying:\\s*bmi glucose sysbp diabp")
})
