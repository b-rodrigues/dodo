# Manual entry: [LASSO] coefpath — Plot path of coefficients after lasso
# URL: https://www.stata.com/manuals/lassocoefpath.pdf

test_that("coefpath: auto example (lasso & elasticnet), legend, xunits, xline, rawcoefs, mono, data()", {
  code <- '
sysuse auto, clear
lasso linear mpg i.foreign i.rep78 headroom weight turn gear_ratio price trunk length displacement, selection(cv, alllambdas) stop(0) rseed(12345)
display "L_N=" e(N)
display "L_P=" e(k_allvars)
display "L_L1=" %12.7f e(lambda_gmax)
display "L_L100=" %12.7f e(lambda_last)
coefpath, saving(cp_default.svg, replace)
coefpath, lineopts(lwidth(thick)) legend(on) saving(cp_legend.svg, replace)
coefpath, lineopts(lwidth(thick)) legend(on) xunits(rlnlambda) xline(.1135) saving(cp_rln.svg, replace)
coefpath, rawcoefs xunits(lnlambda) minmax norefline saving(cp_raw.svg, replace)
coefpath, mono data(cp_data, replace) saving(cp_mono.svg, replace)

elasticnet linear mpg i.foreign i.rep78 headroom weight turn gear_ratio price trunk length displacement, selection(cv, alllambdas) stop(0) rseed(12345)
display "EN_N=" e(N)
display "EN_P=" e(k_allvars)
display "EN_L1=" %12.7f e(lambda_gmax)
coefpath, saving(cp_en.svg, replace)
coefpath, alpha(.75) saving(cp_en75.svg, replace)
'
  res <- run_manual_example(code)
  expect_equal(res$status, 0L, info = res$output)

  # Exact Stata 19 values from coefpath.pdf pp. 6 & 9
  expect_equal(manual_num(res, "L_N"), 69)
  expect_equal(manual_num(res, "L_P"), 15)
  expect_manual_num_approx(res, "L_L1", 4.69114, tol = 1e-4)
  expect_manual_num_approx(res, "L_L100", 0.0004691, tol = 1e-6)

  expect_equal(manual_num(res, "EN_N"), 69)
  expect_equal(manual_num(res, "EN_P"), 15)
  # crossgrid(augmented) max alpha=1 -> 9.382281 = 4.6911404 / 0.5
  expect_manual_num_approx(res, "EN_L1", 9.382281, tol = 1e-4)

  for (f in c("cp_default.svg", "cp_legend.svg", "cp_rln.svg", "cp_raw.svg", "cp_mono.svg", "cp_en.svg", "cp_en75.svg")) {
    expect_manual_plot_saved(res, f)
  }
  expect_manual_plots_distinct(res, c("cp_default.svg", "cp_rln.svg", "cp_raw.svg"))
  expect_manual_plots_distinct(res, c("cp_en.svg", "cp_en75.svg"))

  # Legend SVG should contain covariate labels from auto example
  leg_svg <- paste(readLines(file.path(res$workdir, "cp_legend.svg"), warn = FALSE), collapse = "\n")
  expect_true(grepl("weight", leg_svg))
  expect_true(grepl("0.foreign", leg_svg))

  cp_df <- haven::read_dta(file.path(res$workdir, "cp_data.dta"))
  expect_equal(nrow(cp_df), 100)
})

test_that("coefpath: after dsregress and xporegress on breathe.dta", {
  code <- '
use breathe.dta, clear
do no2
dsregress react no2_class, controls($cc i.($fc)) selection(cv) rseed(12345)
coefpath, for(react) saving(cp_ds.svg, replace)

xporegress react no2_class, controls($cc i.($fc)) selection(cv) xfolds(3) rseed(12345)
coefpath, for(no2_class) xfold(2) saving(cp_xpo.svg, replace)
'
  res <- run_manual_example(code, data = "breathe", files = "no2.do")
  expect_equal(res$status, 0L, info = res$output)
  expect_manual_plot_saved(res, "cp_ds.svg")
  expect_manual_plot_saved(res, "cp_xpo.svg")
})
