# Stata 19 Longitudinal-Data/Panel-Data Reference Manual — xtdata
# https://www.stata.com/manuals/xtxtdata.pdf
#
# Worked examples in `Remarks and examples`:
#   - Example 1: Between-effects transformation (`nlswork.dta`, `xtdata ..., be clear` + `regress`)
#   - Technical note & Example 2: Save `xtdatasmpl`, `xtdata, fe` + `regress`
#   - Example 3: Random-effects transformation (`xtdatasmpl.dta`, `xtdata, clear re ratio(.88721987)` + `regress ..., noconstant`)
#   - Technical note: Scatter plots of Between, Within, and Overall data (`xtdatasmpl.dta`)

test_that("xtdata: Example 1 between-effects transformation on nlswork", {
  code <- c(
    'use "nlswork.dta", clear',
    "generate age2=age^2",
    "generate ttl_exp2 = ttl_exp^2",
    "generate tenure2=tenure^2",
    "generate byte black = race==2",
    "xtdata ln_w grade age* ttl_exp* tenure* black not_smsa south, be clear",
    'display "EX1_REG_START"',
    "regress ln_w grade age* ttl_exp* tenure* black not_smsa south",
    'display "EX1_REG_END"',
    'display "EX1_N=" e(N)',
    'display "EX1_F=" e(F)',
    'display "EX1_R2=" e(r2)',
    'display "EX1_R2A=" e(r2_a)',
    'display "EX1_RMSE=" e(rmse)'
  )

  res <- run_manual_example(code, data = "nlswork")
  expect_identical(res$status, 0L, info = res$output)

  sec <- manual_section(res, "EX1_REG_START", "EX1_REG_END")
  expect_manual_row_approx(sec, "^\\s*Model\\s+(?:[|│]\\s*)?",    c(415.021613, 10, 41.5021613),     tol = 1e-3, label = "ex1 Model")
  expect_manual_row_approx(sec, "^\\s*Residual\\s+(?:[|│]\\s*)?", c(431.954995, 4686, 0.092179896),  tol = 1e-3, label = "ex1 Residual")
  expect_manual_row_approx(sec, "^\\s*Total\\s+(?:[|│]\\s*)?",    c(846.976608, 4696, 0.180361288),  tol = 1e-3, label = "ex1 Total")
  expect_manual_row_approx(sec, ".*Number of obs\\s*=\\s*", 4697, tol = 0, label = "ex1 N")
  expect_manual_row_approx(sec, ".*F\\(10,\\s*4686\\)\\s*=\\s*", 450.23, tol = 1e-2, label = "ex1 F")
  expect_manual_row_approx(sec, ".*Prob > F\\s*=\\s*", 0.0000, tol = 1e-4, label = "ex1 Prob>F")
  expect_manual_row_approx(sec, ".*R-squared\\s*=\\s*", 0.4900, tol = 1e-3, label = "ex1 R2")
  expect_manual_row_approx(sec, ".*Adj R-squared\\s*=\\s*", 0.4889, tol = 1e-3, label = "ex1 Adj R2")
  expect_manual_row_approx(sec, ".*Root MSE\\s*=\\s*", 0.30361, tol = 1e-4, label = "ex1 Root MSE")

  # Rows printed in Example 1 (middle rows are omitted in the manual)
  expect_manual_row_approx(sec, "^\\s*grade\\s+(?:[|│]\\s*)?", c(0.0607602,  0.0020006, 30.37, 0.000,  0.0568382,  0.0646822), tol = 1e-3, label = "ex1 grade")
  expect_manual_row_approx(sec, "^\\s*age\\s+(?:[|│]\\s*)?",   c(0.0323158,  0.0087251,  3.70, 0.000,  0.0152105,  0.0494211), tol = 1e-3, label = "ex1 age")
  expect_manual_row_approx(sec, "^\\s*age2\\s+(?:[|│]\\s*)?",  c(-0.0005997, 0.0001429, -4.20, 0.000, -0.0008799, -0.0003194), tol = 1e-3, label = "ex1 age2")
  expect_manual_row_approx(sec, "^\\s*south\\s+(?:[|│]\\s*)?", c(-0.0993378, 0.010136,  -9.80, 0.000, -0.1192091, -0.0794665), tol = 1e-3, label = "ex1 south")
  expect_manual_row_approx(sec, "^\\s*_cons\\s+(?:[|│]\\s*)?", c(0.3339113,  0.1210434,  2.76, 0.006,  0.0966093,  0.5712133), tol = 1e-3, label = "ex1 _cons")

  expect_manual_num_approx(res, "EX1_N", 4697, tol = 0)
  expect_manual_num_approx(res, "EX1_F", 450.23, tol = 1e-2)
  expect_manual_num_approx(res, "EX1_R2", 0.4900, tol = 1e-3)
  expect_manual_num_approx(res, "EX1_R2A", 0.4889, tol = 1e-3)
  expect_manual_num_approx(res, "EX1_RMSE", 0.30361, tol = 1e-4)
})

test_that("xtdata: Example 2 fixed-effects transformation after keeping sample", {
  code <- c(
    'use "nlswork.dta", clear',
    "generate age2=age^2",
    "generate ttl_exp2 = ttl_exp^2",
    "generate tenure2=tenure^2",
    "generate byte black = race==2",
    "keep id year ln_w grade age* ttl_exp* tenure* black not_smsa south",
    "save xtdatasmpl",
    "xtdata, fe",
    'display "EX2_REG_START"',
    "regress ln_w grade age* ttl_exp* tenure* black not_smsa south",
    'display "EX2_REG_END"',
    'display "EX2_N=" e(N)',
    'display "EX2_F=" e(F)',
    'display "EX2_R2=" e(r2)',
    'display "EX2_R2A=" e(r2_a)',
    'display "EX2_RMSE=" e(rmse)'
  )

  res <- run_manual_example(code, data = "nlswork")
  expect_identical(res$status, 0L, info = res$output)

  sec <- manual_section(res, "EX2_REG_START", "EX2_REG_END")
  expect_manual_output_match(sec, "note:\\s+grade omitted because of collinearity\\.")
  expect_manual_output_match(sec, "note:\\s+black omitted because of collinearity\\.")
  expect_manual_row_approx(sec, "^\\s*Model\\s+(?:[|│]\\s*)?",    c(412.443881, 8, 51.5554852),     tol = 1e-3, label = "ex2 Model")
  expect_manual_row_approx(sec, "^\\s*Residual\\s+(?:[|│]\\s*)?", c(1976.12232, 28082, 0.070369714), tol = 1e-3, label = "ex2 Residual")
  expect_manual_row_approx(sec, "^\\s*Total\\s+(?:[|│]\\s*)?",    c(2388.5662, 28090, 0.085032617),  tol = 1e-3, label = "ex2 Total")
  expect_manual_row_approx(sec, ".*Number of obs\\s*=\\s*", 28091, tol = 0, label = "ex2 N")
  expect_manual_row_approx(sec, ".*F\\(8,\\s*28082\\)\\s*=\\s*", 732.64, tol = 1e-2, label = "ex2 F")
  expect_manual_row_approx(sec, ".*Prob > F\\s*=\\s*", 0.0000, tol = 1e-4, label = "ex2 Prob>F")
  expect_manual_row_approx(sec, ".*R-squared\\s*=\\s*", 0.1727, tol = 1e-3, label = "ex2 R2")
  expect_manual_row_approx(sec, ".*Adj R-squared\\s*=\\s*", 0.1724, tol = 1e-3, label = "ex2 Adj R2")
  expect_manual_row_approx(sec, ".*Root MSE\\s*=\\s*", 0.26527, tol = 1e-4, label = "ex2 Root MSE")

  expect_manual_output_match(sec, "^\\s*grade\\s+(?:[|│]\\s*)?0\\s+\\(omitted\\)")
  expect_manual_row_approx(sec, "^\\s*age\\s+(?:[|│]\\s*)?",      c(0.0359987,  0.0030903,  11.65, 0.000,  0.0299415,  0.0420558), tol = 1e-3, label = "ex2 age")
  expect_manual_row_approx(sec, "^\\s*age2\\s+(?:[|│]\\s*)?",     c(-0.000723,  0.0000486, -14.88, 0.000, -0.0008183, -0.0006277), tol = 1e-3, label = "ex2 age2")
  expect_manual_row_approx(sec, "^\\s*ttl_exp\\s+(?:[|│]\\s*)?",  c(0.0334668,  0.0027061,  12.37, 0.000,  0.0281627,  0.0387708), tol = 1e-3, label = "ex2 ttl_exp")
  expect_manual_row_approx(sec, "^\\s*ttl_exp2\\s+(?:[|│]\\s*)?", c(0.0002163,  0.0001166,   1.86, 0.064, -0.0000122,  0.0004447), tol = 1e-3, label = "ex2 ttl_exp2")
  expect_manual_row_approx(sec, "^\\s*tenure\\s+(?:[|│]\\s*)?",   c(0.0357539,  0.0016871,  21.19, 0.000,  0.0324472,  0.0390606), tol = 1e-3, label = "ex2 tenure")
  expect_manual_row_approx(sec, "^\\s*tenure2\\s+(?:[|│]\\s*)?",  c(-0.0019701, 0.0001141, -17.27, 0.000, -0.0021937, -0.0017465), tol = 1e-3, label = "ex2 tenure2")
  expect_manual_output_match(sec, "^\\s*black\\s+(?:[|│]\\s*)?0\\s+\\(omitted\\)")
  expect_manual_row_approx(sec, "^\\s*not_smsa\\s+(?:[|│]\\s*)?", c(-0.0890108, 0.0086982, -10.23, 0.000, -0.1060597, -0.0719619), tol = 1e-3, label = "ex2 not_smsa")
  expect_manual_row_approx(sec, "^\\s*south\\s+(?:[|│]\\s*)?",    c(-0.0606309, 0.0099761,  -6.08, 0.000, -0.0801845, -0.0410772), tol = 1e-3, label = "ex2 south")
  expect_manual_row_approx(sec, "^\\s*_cons\\s+(?:[|│]\\s*)?",    c(1.03732,    0.0443093,  23.41, 0.000,  0.9504716,  1.124168),  tol = 1e-3, label = "ex2 _cons")

  expect_manual_num_approx(res, "EX2_N", 28091, tol = 0)
  expect_manual_num_approx(res, "EX2_F", 732.64, tol = 1e-2)
  expect_manual_num_approx(res, "EX2_R2", 0.1727, tol = 1e-3)
  expect_manual_num_approx(res, "EX2_R2A", 0.1724, tol = 1e-3)
  expect_manual_num_approx(res, "EX2_RMSE", 0.26527, tol = 1e-4)
})

test_that("xtdata: Example 3 random-effects transformation on xtdatasmpl", {
  code <- c(
    'use "xtdatasmpl.dta", clear',
    'display "EX3_XT_START"',
    "xtdata, clear re ratio(.88721987)",
    'display "EX3_XT_END"',
    'display "EX3_REG_START"',
    "regress ln_w grade age* ttl_exp* tenure* black not_smsa south constant, noconstant",
    'display "EX3_REG_END"',
    'display "EX3_N=" e(N)',
    'display "EX3_F=" e(F)',
    'display "EX3_R2=" e(r2)',
    'display "EX3_R2A=" e(r2_a)',
    'display "EX3_RMSE=" e(rmse)'
  )

  res <- run_manual_example(code, data = "xtdatasmpl")
  expect_identical(res$status, 0L, info = res$output)

  sec_xt <- manual_section(res, "EX3_XT_START", "EX3_XT_END")
  expect_manual_output_match(sec_xt, "theta")
  expect_manual_output_match(sec_xt, "min\\s+5%\\s+median\\s+95%\\s+max")
  expect_manual_row_approx(sec_xt, "^\\s*(?=0\\.)", c(0.2520, 0.2520, 0.5499, 0.7016, 0.7206), tol = 1e-3, label = "ex3 theta")

  sec <- manual_section(res, "EX3_REG_START", "EX3_REG_END")
  expect_manual_row_approx(sec, "^\\s*Model\\s+(?:[|│]\\s*)?",    c(13271.7208, 11, 1206.52007),     tol = 1e-2, label = "ex3 Model")
  expect_manual_row_approx(sec, "^\\s*Residual\\s+(?:[|│]\\s*)?", c(2368.74223, 28080, 0.084356917), tol = 1e-3, label = "ex3 Residual")
  expect_manual_row_approx(sec, "^\\s*Total\\s+(?:[|│]\\s*)?",    c(15640.463, 28091, 0.556778435),  tol = 1e-2, label = "ex3 Total")
  expect_manual_row_approx(sec, ".*Number of obs\\s*=\\s*", 28091, tol = 0, label = "ex3 N")
  expect_manual_row_approx(sec, ".*F\\(11,\\s*28080\\)\\s*=\\s*", 14302.56, tol = 0.05, label = "ex3 F")
  expect_manual_row_approx(sec, ".*Prob > F\\s*=\\s*", 0.0000, tol = 1e-4, label = "ex3 Prob>F")
  expect_manual_row_approx(sec, ".*R-squared\\s*=\\s*", 0.8486, tol = 1e-3, label = "ex3 R2")
  expect_manual_row_approx(sec, ".*Adj R-squared\\s*=\\s*", 0.8485, tol = 1e-3, label = "ex3 Adj R2")
  expect_manual_row_approx(sec, ".*Root MSE\\s*=\\s*", 0.29044, tol = 1e-4, label = "ex3 Root MSE")

  # Rows printed in Example 3 (middle rows are omitted in the manual)
  expect_manual_row_approx(sec, "^\\s*grade\\s+(?:[|│]\\s*)?",    c(0.0646499,  0.0017812,  36.30, 0.000,  0.0611587,  0.0681411), tol = 1e-3, label = "ex3 grade")
  expect_manual_row_approx(sec, "^\\s*age\\s+(?:[|│]\\s*)?",      c(0.0368059,  0.0031195,  11.80, 0.000,  0.0306915,  0.0429203), tol = 1e-3, label = "ex3 age")
  expect_manual_row_approx(sec, "^\\s*age2\\s+(?:[|│]\\s*)?",     c(-0.0007133, 0.00005,   -14.27, 0.000, -0.0008113, -0.0006153), tol = 1e-3, label = "ex3 age2")
  expect_manual_row_approx(sec, "^\\s*south\\s+(?:[|│]\\s*)?",    c(-0.0868922, 0.0073032, -11.90, 0.000, -0.1012068, -0.0725775), tol = 1e-3, label = "ex3 south")
  expect_manual_row_approx(sec, "^\\s*constant\\s+(?:[|│]\\s*)?", c(0.2387206,  0.049469,    4.83, 0.000,  0.141759,   0.3356822), tol = 1e-3, label = "ex3 constant")

  expect_manual_num_approx(res, "EX3_N", 28091, tol = 0)
  expect_manual_num_approx(res, "EX3_F", 14302.56, tol = 0.05)
  expect_manual_num_approx(res, "EX3_R2", 0.8486, tol = 1e-3)
  expect_manual_num_approx(res, "EX3_R2A", 0.8485, tol = 1e-3)
  expect_manual_num_approx(res, "EX3_RMSE", 0.29044, tol = 1e-4)
})

test_that("xtdata: Technical note scatter plots of between, within, and overall data", {
  code <- c(
    'use "xtdatasmpl.dta", clear',
    "xtdata, be",
    "scatter ln_wage age, title(Between data) msymbol(o) msize(tiny)",
    'graph export "xtdata_be.svg", replace',
    'use "xtdatasmpl.dta", clear',
    "xtdata, fe",
    "scatter ln_wage age, title(Within data) msymbol(o) msize(tiny)",
    'graph export "xtdata_fe.svg", replace',
    'use "xtdatasmpl.dta", clear',
    "scatter ln_wage age, title(Overall data) msymbol(o) msize(tiny)",
    'graph export "xtdata_overall.svg", replace'
  )

  res <- run_manual_example(code, data = "xtdatasmpl")
  expect_identical(res$status, 0L, info = res$output)

  expect_manual_plot_saved(res, "xtdata_be.svg")
  expect_manual_plot_saved(res, "xtdata_fe.svg")
  expect_manual_plot_saved(res, "xtdata_overall.svg")
  expect_manual_plots_distinct(res, c("xtdata_be.svg", "xtdata_fe.svg", "xtdata_overall.svg"))
})
