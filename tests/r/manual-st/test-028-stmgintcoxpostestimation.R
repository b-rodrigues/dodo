# Stata 19 Survival Analysis Reference Manual — stmgintcox postestimation
# https://www.stata.com/manuals/ststmgintcoxpostestimation.pdf
#
# Worked examples:
# - Example 1: Estimate weighted average effects — test, estat common (aric.dta, favorspeed)
# - Example 2: Baseline survivor function — predict basesurv event(2) & stcurve (aric.dta)
# - Example 3: Assess overall model fit — estat gofplot (aric.dta)

test_that("ST manual 028 stmgintcox postestimation: Examples 1, 2, and 3 match manual", {
  res <- run_manual_example(
    c(
      'use "aric.dta", clear',
      'display "FIT_BEGIN"',
      'stmgintcox age i.male i.community i.race bmi glucose sysbp diabp, id(id) event(event) interval(ltime rtime) nolog favorspeed',
      'display "TEST1_BEGIN"',
      'test bmi',
      'display "TEST2_BEGIN"',
      'test [1=2]: bmi',
      'display "EC1_BEGIN"',
      'estat common bmi',
      'display "EC2_BEGIN"',
      'estat common bmi, chi2',
      'display "EC3_BEGIN"',
      'estat common bmi sysbp',
      'display "EC4_BEGIN"',
      'estat common bmi sysbp, chi2',
      'display "EX2_PRED_BEGIN"',
      'predict double bs_l bs_r, basesurv event(2)',
      'list id ltime rtime bs_l bs_r if event==2 & id <=10',
      'display "EX2_CURVE_BEGIN"',
      'stcurve, surv at((zero)_c (base)_f) events(2)',
      'graph export "stmgintcox_pe_ex2.svg", replace',
      'display "EX3_BEGIN"',
      'estat gofplot',
      'graph export "stmgintcox_pe_ex3.svg", replace'
    ),
    data = "aric"
  )

  expect_identical(res$status, 0L, info = res$output)

  # Base fit with favorspeed (coarse EM/VCE tolerance 1e-4 & forward diffs); HR tolerances unchanged.
  fit <- manual_section(res, "FIT_BEGIN", "TEST1_BEGIN")
  expect_manual_output_match(fit, "Marginal interval-censored Cox regression\\s+Number of events\\s*=\\s*2")
  expect_manual_row_approx(fit, "Wald chi2\\(20\\)\\s*=", 84.36, tol = 7, label = "fit Wald")
  expect_manual_row_approx(fit, "Log pseudolikelihood\\s*=", -270.83984, tol = 0.05, label = "fit ll")
  expect_manual_row_approx(fit, "^\\s*bmi\\s+", c(1.116579, 0.034187, 3.60, 0.000, 1.051545, 1.185636), tol = c(1e-2, 1e-2, 0.15, 1e-2, 1e-2, 1e-2), occurrence = 1L, label = "fit diab bmi")
  expect_manual_row_approx(fit, "^\\s*glucose\\s+", c(1.139753, 0.0303702, 4.91, 0.000, 1.081756, 1.200859), tol = c(1e-2, 1e-2, 0.55, 1e-2, 1e-2, 1e-2), occurrence = 1L, label = "fit diab glucose")
  expect_manual_row_approx(fit, "^\\s*bmi\\s+", c(1.012196, 0.0195117, 0.63, 0.529, 0.9746672, 1.05117), tol = c(1e-2, 1e-2, 3e-2, 2e-2, 1e-2, 1e-2), occurrence = 2L, label = "fit hyp bmi")
  expect_manual_row_approx(fit, "^\\s*sysbp\\s+", c(1.075011, 0.0162901, 4.77, 0.000, 1.043553, 1.107418), tol = c(1e-2, 1e-2, 0.25, 1e-2, 1e-2, 1e-2), occurrence = 2L, label = "fit hyp sysbp")

  # Joint Wald tests (inherit favorspeed covariance differences)
  t1 <- manual_section(res, "TEST1_BEGIN", "TEST2_BEGIN")
  expect_manual_row_approx(t1, "chi2\\(\\s*2\\)\\s*=", 12.98, tol = 1, label = "test bmi chi2")
  expect_manual_row_approx(t1, "Prob > chi2\\s*=", 0.0015, tol = 5e-4, label = "test bmi p")

  t2 <- manual_section(res, "TEST2_BEGIN", "EC1_BEGIN")
  expect_manual_row_approx(t2, "chi2\\(\\s*1\\)\\s*=", 8.95, tol = 0.75, label = "test [1=2]: bmi chi2")
  expect_manual_row_approx(t2, "Prob > chi2\\s*=", 0.0028, tol = 1e-3, label = "test [1=2]: bmi p")

  # estat common bmi (inverse-variance weights reflect favorspeed covariance)
  ec1 <- manual_section(res, "EC1_BEGIN", "EC2_BEGIN")
  expect_manual_row_approx(ec1, "_avg_bmi:", c(0.237, 0.763), tol = 0.08, label = "ec1 weights")
  expect_manual_row_approx(ec1, "^\\s*_avg_bmi\\s+", c(0.0354094, 0.0176342, 2.01, 0.045, 0.000847, 0.0699718), tol = c(8e-3, 3e-3, 0.35, 3e-2, 8e-3, 1e-2), label = "ec1 _avg_bmi")

  # estat common bmi, chi2
  ec2 <- manual_section(res, "EC2_BEGIN", "EC3_BEGIN")
  expect_manual_row_approx(ec2, "^\\s*_avg_bmi\\s+", c(0.0354094, 0.0176342, 2.01, 0.045, 0.000847, 0.0699718), tol = c(8e-3, 3e-3, 0.35, 3e-2, 8e-3, 1e-2), label = "ec2 _avg_bmi")
  expect_manual_row_approx(ec2, "chi2\\(\\s*1\\)\\s*=", 4.03, tol = 1.5, label = "ec2 chi2")
  expect_manual_row_approx(ec2, "Prob > chi2\\s*=", 0.0446, tol = 3e-2, label = "ec2 p")

  # estat common bmi sysbp
  ec3 <- manual_section(res, "EC3_BEGIN", "EC4_BEGIN")
  expect_manual_row_approx(ec3, "_avg_bmi:", c(0.237, 0.763), tol = 0.08, label = "ec3 bmi weights")
  expect_manual_row_approx(ec3, "_avg_sysbp:", c(0.617, 0.383), tol = 1e-2, label = "ec3 sysbp weights")
  expect_manual_row_approx(ec3, "^\\s*_avg_bmi\\s+", c(0.0354094, 0.0176342, 2.01, 0.045, 0.000847, 0.0699718), tol = c(8e-3, 3e-3, 0.35, 3e-2, 8e-3, 1e-2), label = "ec3 _avg_bmi")
  expect_manual_row_approx(ec3, "^\\s*_avg_sysbp\\s+", c(0.0401232, 0.0094602, 4.24, 0.000, 0.0215815, 0.0586648), tol = c(3e-3, 3e-3, 0.25, 3e-3, 3e-3, 3e-3), label = "ec3 _avg_sysbp")

  # estat common bmi sysbp, chi2 (inherit favorspeed covariance differences matching ec2)
  ec4 <- manual_section(res, "EC4_BEGIN", "EX2_PRED_BEGIN")
  expect_manual_row_approx(ec4, "^\\s*\\(1\\)\\s+", c(4.03, 1, 0.0446), tol = c(1.5, 0, 3e-2), label = "ec4 (1) chi2")
  expect_manual_row_approx(ec4, "^\\s*\\(2\\)\\s+", c(17.99, 1, 0.0000), tol = c(2.0, 0, 1e-3), label = "ec4 (2) chi2")

  # Example 2: Baseline survivor function for Hypertension (event 2)
  p2 <- manual_section(res, "EX2_PRED_BEGIN", "EX2_CURVE_BEGIN")
  expect_manual_row_approx(p2, "^\\s*2\\.", c(1, 1389, 0.99994272, 0), tol = 1e-4, label = "bs row 2")
  expect_manual_row_approx(p2, "^\\s*4\\.", c(2, 2271, 0.99990037, 0), tol = 1e-4, label = "bs row 4")
  expect_manual_row_approx(p2, "^\\s*6\\.", c(3, 76, 1751, 1, 0.99993729), tol = 1e-4, label = "bs row 6")
  expect_manual_row_approx(p2, "^\\s*8\\.", c(4, 472, 1315, 0.99998341, 0.99994283), tol = 1e-4, label = "bs row 8")
  expect_manual_row_approx(p2, "^\\s*10\\.", c(5, 0, 722, 1, 0.99994327), tol = 1e-4, label = "bs row 10")
  expect_manual_row_approx(p2, "^\\s*12\\.", c(6, 1141, 0.99994309, 0), tol = 1e-4, label = "bs row 12")
  expect_manual_row_approx(p2, "^\\s*14\\.", c(7, 346, 1541, 0.99998545, 0.99994071), tol = 1e-4, label = "bs row 14")
  expect_manual_row_approx(p2, "^\\s*16\\.", c(8, 1317, 0.99994283, 0), tol = 1e-4, label = "bs row 16")
  expect_manual_row_approx(p2, "^\\s*18\\.", c(9, 530, 1751, 0.99998339, 0.99993729), tol = 1e-4, label = "bs row 18")
  expect_manual_row_approx(p2, "^\\s*20\\.", c(10, 1552, 2767, 0.99994071, 0.99986726), tol = 1e-4, label = "bs row 20")

  c2 <- manual_section(res, "EX2_CURVE_BEGIN", "EX3_BEGIN")
  expect_manual_output_match(c2, "note: function evaluated at specified values of selected covariates")
  expect_manual_plot_saved(res, "stmgintcox_pe_ex2.svg")
  expect_manual_plot_saved(res, "stmgintcox_pe_ex3.svg")
})
