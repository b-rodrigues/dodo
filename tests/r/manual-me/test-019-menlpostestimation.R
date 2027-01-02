# Stata 19 Multilevel Mixed-Effects Reference Manual — menl postestimation
# https://www.stata.com/manuals/memenlpostestimation.pdf
#
# Worked examples:
# - Example 1: Testing variance components (soybean.dta)
# - Example 2: Obtaining predictions (soybean.dta)
# - Example 3: Checking model assumptions based on residuals (soybean.dta)
# - Example 4: estat group and level-specific predictions (wafer.dta)

test_that("ME manual 019 menl postestimation: Examples 1, 2, and 3 soybean.dta match manual", {
  res <- run_manual_example(
    c(
      'use "soybean.dta", clear',
      'display "FIT_BEGIN"',
      'menl weight = {phi1:}/(1+exp(-(time-{phi2:})/{phi3:})), define(phi1: i.year U1[plot]) define(phi2: i.year i.variety) define(phi3: i.year, xb) resvariance(power _yhat, noconstant)',
      'display "TEST_BEGIN"',
      'test _b[/Residual:delta] = 0',
      'predict u1, reffects',
      'by plot, sort: generate tolist = (_n==1)',
      'display "U1_BEGIN"',
      'list plot u1 if plot <=10 & tolist',
      'predict fitweight, yhat',
      'twoway connected weight fitweight time if plot<=9, sort by(plot)',
      'graph export "ex2_fit.svg", replace',
      'predict rs, rstandard',
      'display "RS_BEGIN"',
      'summarize rs',
      'qnorm rs',
      'graph export "ex3_qnorm.svg", replace'
    ),
    data = "soybean"
  )

  expect_identical(res$status, 0L, info = res$output)

  fit <- manual_section(res, "FIT_BEGIN", "TEST_BEGIN")
  expect_manual_row_approx(fit, "Wald chi2\\(7\\)\\s*=", 193.98, tol = 2.0, label = "Wald")
  expect_manual_row_approx(fit, "log likelihood\\s*=", -314.49851, tol = 0.2, label = "ll")
  expect_manual_row_approx(fit, "var\\(U1\\)", c(4.260962, 1.114483), tol = 0.05, label = "var U1")
  expect_manual_row_approx(fit, "delta\\s+", c(0.9667451, 0.0229472), tol = 1e-2, label = "delta")

  tst <- manual_section(res, "TEST_BEGIN", "U1_BEGIN")
  expect_manual_row_approx(tst, "chi2\\(\\s*1\\)\\s*=", 1774.87, tol = 10.0, label = "test chi2")

  u1 <- manual_section(res, "U1_BEGIN", "RS_BEGIN")
  expect_manual_row_approx(u1, "1988F4\\s+", -1.716238, tol = 0.05, label = "1988F4 u1")
  expect_manual_row_approx(u1, "1988F3\\s+", 1.353845, tol = 0.05, label = "1988F3 u1")
  expect_manual_row_approx(u1, "1988P5\\s+", -0.9152615, tol = 0.05, label = "1988P5 u1")

  rs <- manual_section(res, "RS_BEGIN")
  expect_manual_row_approx(rs, "^\\s*rs\\s+", c(412, 0.0150192, 0.9564895, -2.547287, 3.661603), tol = 0.05, label = "rs sum")

  expect_manual_plot_saved(res, "ex2_fit.svg")
  expect_manual_plot_saved(res, "ex3_qnorm.svg")
})

test_that("ME manual 019 menl postestimation: Example 4 wafer.dta estat group and relevel match manual", {
  res <- run_manual_example(
    c(
      'use "wafer.dta", clear',
      'display "FIT_BEGIN"',
      'menl current = {phi1:}+{phi2}*cos({phi3}*voltage + _pi/4), define(phi1: voltage W0[wafer] S0[wafer>site] c.voltage#(W1[wafer] S1[wafer>site]))',
      'display "GRP_BEGIN"',
      'estat group',
      'predict u_wafer*, reffects relevel(wafer)',
      'display "DESC_BEGIN"',
      'describe u_wafer*',
      'predict curr_wafer, yhat relevel(wafer)',
      'display "LIST_BEGIN"',
      'list wafer site current curr_wafer in 1/10'
    ),
    data = "wafer"
  )

  expect_identical(res$status, 0L, info = res$output)

  fit <- manual_section(res, "FIT_BEGIN", "GRP_BEGIN")
  expect_manual_row_approx(fit, "log likelihood\\s*=", 503.60719, tol = 0.5, label = "ll")
  expect_manual_row_approx(fit, "var\\(W0\\)", c(0.0048116, 0.0027516), tol = 1e-3, label = "var W0")
  expect_manual_row_approx(fit, "var\\(Residual\\)", c(0.001069, 0.0000952), tol = 5e-4, label = "var res")

  grp <- manual_section(res, "GRP_BEGIN", "DESC_BEGIN")
  expect_manual_row_approx(grp, "wafer\\s+", c(10, 40, 40.0, 40), tol = 0.1, occurrence = 1L, label = "wafer grp")
  expect_manual_row_approx(grp, "site\\s+", c(80, 5, 5.0, 5), tol = 0.1, label = "site grp")

  dsc <- manual_section(res, "DESC_BEGIN", "LIST_BEGIN")
  expect_manual_output_match(dsc, "BLUP r\\.e\\. for W0\\[wafer\\]")
  expect_manual_output_match(dsc, "BLUP r\\.e\\. for W1\\[wafer\\]")

  lst <- manual_section(res, "LIST_BEGIN")
  expect_manual_row_approx(lst, "^\\s*1\\.\\s+", c(1, 1, 0.90088, 0.8898317), tol = 5e-3, label = "obs 1")
  expect_manual_row_approx(lst, "^\\s*5\\.\\s+", c(1, 1, 15.934, 15.91457), tol = 5e-3, label = "obs 5")
  expect_manual_row_approx(lst, "^\\s*10\\.\\s+", c(1, 2, 16.294, 15.91457), tol = 5e-3, label = "obs 10")
})
