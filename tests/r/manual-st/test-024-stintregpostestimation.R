# Stata 19 Survival Analysis Reference Manual — stintreg postestimation
# https://www.stata.com/manuals/ststintregpostestimation.pdf
#
# Worked examples:
# - Example 1: Obtaining predictions — predict median time/lntime, tabulate, margins (cosmesis.dta)
# - Example 2: Obtaining survivor probabilities — predict surv_l surv_u, surv (cosmesis.dta)
# - Example 3: Martingale-like residuals — predict mg, mgale & scatter (cosmesis.dta)
# - Example 4: Assess overall model fit — estat gofplot for exponential vs Weibull (cosmesis.dta)

test_that("ST manual 024 stintreg postestimation: Examples 1 and 2 predictions and margins match manual", {
  res <- run_manual_example(
    c(
      'use "cosmesis.dta", clear',
      'quietly stintreg i.treat, interval(ltime rtime) distribution(weibull)',
      'display "EX1_TAB_TIME_BEGIN"',
      'predict time, median time',
      'predict lntime, median lntime',
      'tabulate treat, summarize(time) means freq',
      'display "EX1_TAB_LN_BEGIN"',
      'tabulate treat, summarize(lntime) means freq',
      'display "EX1_MARG_TIME_BEGIN"',
      'margins treat, predict(median time)',
      'display "EX1_MARG_LN_BEGIN"',
      'margins treat, predict(median lntime)',
      'display "EX2_BEGIN"',
      'predict surv_l surv_u, surv',
      'list ltime rtime treat surv_l surv_u in 1/10'
    ),
    data = "cosmesis"
  )

  expect_identical(res$status, 0L, info = res$output)

  tt <- manual_section(res, "EX1_TAB_TIME_BEGIN", "EX1_TAB_LN_BEGIN")
  expect_manual_row_approx(tt, "^\\s*Radio\\s+", c(39.332397, 46), tol = 1e-2, label = "tab time Radio")
  expect_manual_row_approx(tt, "^\\s*Radio\\+Che\\s+", c(22.300791, 48), tol = 1e-2, label = "tab time Radio+Che")
  expect_manual_row_approx(tt, "^\\s*Total\\s+", c(30.635407, 94), tol = 1e-2, label = "tab time Total")

  tl <- manual_section(res, "EX1_TAB_LN_BEGIN", "EX1_MARG_TIME_BEGIN")
  expect_manual_row_approx(tl, "^\\s*Radio\\s+", c(3.6720486, 46), tol = 1e-3, label = "tab lntime Radio")
  expect_manual_row_approx(tl, "^\\s*Radio\\+Che\\s+", c(3.1046221, 48), tol = 1e-3, label = "tab lntime Radio+Che")
  expect_manual_row_approx(tl, "^\\s*Total\\s+", c(3.3822989, 94), tol = 1e-3, label = "tab lntime Total")

  mt <- manual_section(res, "EX1_MARG_TIME_BEGIN", "EX1_MARG_LN_BEGIN")
  expect_manual_output_match(mt, "Adjusted predictions\\s+Number of obs\\s*=\\s*94")
  expect_manual_output_match(mt, "Model VCE:\\s*OIM")
  expect_manual_row_approx(mt, "^\\s*Radio\\s+", c(39.3324, 5.342493, 7.36, 0.000, 28.8613, 49.80349), tol = 1e-2, label = "margins time Radio")
  expect_manual_row_approx(mt, "^\\s*Radio\\+Chemo\\s+", c(22.30079, 2.436642, 9.15, 0.000, 17.52506, 27.07652), tol = 1e-2, label = "margins time Radio+Chemo")

  ml <- manual_section(res, "EX1_MARG_LN_BEGIN", "EX2_BEGIN")
  expect_manual_output_match(ml, "Adjusted predictions\\s+Number of obs\\s*=\\s*94")
  expect_manual_row_approx(ml, "^\\s*Radio\\s+", c(3.672049, 0.1358293, 27.03, 0.000, 3.405828, 3.938269), tol = 2e-3, label = "margins lntime Radio")
  expect_manual_row_approx(ml, "^\\s*Radio\\+Chemo\\s+", c(3.104622, 0.1092626, 28.41, 0.000, 2.890471, 3.318773), tol = 2e-3, label = "margins lntime Radio+Chemo")

  ex2 <- manual_section(res, "EX2_BEGIN")
  expect_manual_output_match(ex2, "\\(38 missing values generated\\)")
  expect_manual_row_approx(ex2, "^\\s*1\\.", c(0, 7, 1, 0.95814), tol = 1e-3, label = "surv row 1")
  expect_manual_row_approx(ex2, "^\\s*2\\.", c(0, 8, 1, 0.948338), tol = 1e-3, label = "surv row 2")
  expect_manual_row_approx(ex2, "^\\s*3\\.", c(0, 5, 1, 0.9754614), tol = 1e-3, label = "surv row 3")
  expect_manual_row_approx(ex2, "^\\s*4\\.", c(4, 11, 0.9828176, 0.9151379), tol = 1e-3, label = "surv row 4")
  expect_manual_row_approx(ex2, "^\\s*5\\.", c(5, 12, 0.9754614, 0.9029849), tol = 1e-3, label = "surv row 5")
  expect_manual_row_approx(ex2, "^\\s*6\\.", c(5, 11, 0.9754614, 0.9151379), tol = 1e-3, label = "surv row 6")
  expect_manual_row_approx(ex2, "^\\s*7\\.", c(6, 10, 0.967206, 0.9267811), tol = 1e-3, label = "surv row 7")
  expect_manual_row_approx(ex2, "^\\s*8\\.", c(7, 16, 0.95814, 0.8501493), tol = 1e-3, label = "surv row 8")
  expect_manual_row_approx(ex2, "^\\s*9\\.", c(7, 14, 0.95814, 0.8773297), tol = 1e-3, label = "surv row 9")
  expect_manual_row_approx(ex2, "^\\s*10\\.", c(11, 15, 0.9151379, 0.8639108), tol = 1e-3, label = "surv row 10")
})

test_that("ST manual 024 stintreg postestimation: Examples 3 and 4 mgale scatter and gofplot match manual", {
  res <- run_manual_example(
    c(
      'use "cosmesis.dta", clear',
      'quietly stintreg i.treat, interval(ltime rtime) distribution(weibull)',
      'display "EX3_BEGIN"',
      'predict mg, mgale',
      'scatter mg age',
      'graph export "stintreg_pe_ex3.svg", replace',
      'stintreg i.treat age, interval(ltime rtime) distribution(weibull)',
      'display "EX4_EXP_BEGIN"',
      'quietly stintreg i.treat, interval(ltime rtime) distribution(exponential)',
      'estat gofplot',
      'graph export "stintreg_pe_ex4_exp.svg", replace',
      'display "EX4_WEIB_BEGIN"',
      'quietly stintreg i.treat, interval(ltime rtime) distribution(weibull)',
      'estat gofplot',
      'graph export "stintreg_pe_ex4_weib.svg", replace'
    ),
    data = "cosmesis"
  )

  expect_identical(res$status, 0L, info = res$output)

  expect_manual_plot_saved(res, "stintreg_pe_ex3.svg")
  expect_manual_plot_saved(res, "stintreg_pe_ex4_exp.svg")
  expect_manual_plot_saved(res, "stintreg_pe_ex4_weib.svg")
  expect_manual_plots_distinct(res, c("stintreg_pe_ex4_exp.svg", "stintreg_pe_ex4_weib.svg"))
})
