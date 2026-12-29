# Manual entry: [LASSO] cvplot — Plot cross-validation function after lasso
# URL: https://www.stata.com/manuals/lassocvplot.pdf

test_that("cvplot: quick starts, se, seline, hrefline, xunits, alpha(), data(), and ds/xpo", {
  code <- '
sysuse auto, clear
lasso linear mpg i.foreign i.rep78 headroom weight turn gear_ratio price trunk length displacement, selection(cv, alllambdas) stop(0) rseed(12345)
cvplot, saving(cv_default.svg, replace)
cvplot, seline saving(cv_seline.svg, replace)
cvplot, se hrefline minmax saving(cv_se.svg, replace)
cvplot, xunits(lnlambda) nocvline saving(cv_ln.svg, replace)
cvplot, xunits(l1norm) saving(cv_l1.svg, replace)
cvplot, xunits(l1normraw) saving(cv_l1raw.svg, replace)
lassoselect id = 15
cvplot, nolsline saving(cv_nols.svg, replace)
cvplot, data(cv_data, replace) saving(cv_data_plot.svg, replace)

elasticnet linear mpg i.foreign i.rep78 headroom weight turn gear_ratio price trunk length displacement, selection(cv, alllambdas) stop(0) rseed(12345)
cvplot, alpha(.5) saving(cv_en50.svg, replace)
cvplot, alpha(1) saving(cv_en100.svg, replace)

dsregress mpg weight, controls(i.foreign i.rep78 headroom turn gear_ratio price trunk length displacement) selection(cv) rseed(12345)
cvplot, for(mpg) se saving(cv_ds.svg, replace)

xporegress mpg weight, controls(i.foreign i.rep78 headroom turn gear_ratio price trunk length displacement) selection(cv) xfolds(2) resample(2) rseed(12345)
cvplot, for(weight) xfold(2) resample(1) saving(cv_xpo.svg, replace)
cvplot, for(weight) xfold(2) resample(1) xunits(l1norm) saving(cv_xpo_l1.svg, replace)
'
  res <- run_manual_example(code)
  expect_equal(res$status, 0L, info = res$output)

  svgs <- c(
    "cv_default.svg", "cv_seline.svg", "cv_se.svg", "cv_ln.svg",
    "cv_l1.svg", "cv_l1raw.svg", "cv_nols.svg", "cv_en50.svg",
    "cv_en100.svg", "cv_ds.svg", "cv_xpo.svg", "cv_xpo_l1.svg"
  )
  for (f in svgs) expect_manual_plot_saved(res, f)
  expect_manual_plots_distinct(res, c("cv_default.svg", "cv_se.svg", "cv_ln.svg", "cv_l1.svg", "cv_l1raw.svg"))
  expect_manual_plots_distinct(res, c("cv_en50.svg", "cv_en100.svg"))
  expect_manual_plots_distinct(res, c("cv_xpo.svg", "cv_xpo_l1.svg"))

  cv_df <- haven::read_dta(file.path(res$workdir, "cv_data.dta"))
  expect_equal(nrow(cv_df), 100)
  expect_true(any(grepl("cv", names(cv_df), ignore.case = TRUE)))
})
