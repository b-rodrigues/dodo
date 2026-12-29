# Manual entry: [LASSO] bicplot — Plot Bayesian information criterion function after lasso
# URL: https://www.stata.com/manuals/lassobicplot.pdf

test_that("bicplot: quick starts, xunits, reference line options, elasticnet alpha(), data(), and ds/xpo", {
  code <- '
sysuse auto, clear
lasso linear mpg i.foreign i.rep78 headroom weight turn gear_ratio price trunk length displacement, selection(bic, alllambdas) stop(0)
bicplot, saving(bic_default.svg, replace)
bicplot, xunits(lnlambda) minmax nobicline saving(bic_ln.svg, replace)
bicplot, xunits(l1norm) saving(bic_l1.svg, replace)
bicplot, xunits(l1normraw) saving(bic_l1raw.svg, replace)
lassoselect id = 15
bicplot, nolsline saving(bic_nols.svg, replace)
bicplot, data(bic_data, replace) saving(bic_data_plot.svg, replace)

elasticnet linear mpg i.foreign i.rep78 headroom weight turn gear_ratio price trunk length displacement, selection(bic, alllambdas) stop(0)
bicplot, alpha(.5) saving(bic_en50.svg, replace)
bicplot, alpha(1) saving(bic_en100.svg, replace)

preserve
use bic_data.dta, clear
display "BICDATA_N=" _N
describe, short
display "BICDATA_K=" r(k)
restore

dsregress mpg weight, controls(i.foreign i.rep78 headroom turn gear_ratio price trunk length displacement) selection(bic)
bicplot, for(mpg) saving(bic_ds.svg, replace)

xporegress mpg weight, controls(i.foreign i.rep78 headroom turn gear_ratio price trunk length displacement) selection(bic) xfolds(3) rseed(123)
bicplot, for(mpg) xfold(2) saving(bic_xpo.svg, replace)
bicplot, for(mpg) xfold(2) xunits(l1norm) saving(bic_xpo_l1.svg, replace)
'
  res <- run_manual_example(code)
  expect_equal(res$status, 0L, info = res$output)

  svgs <- c(
    "bic_default.svg", "bic_ln.svg", "bic_l1.svg", "bic_l1raw.svg",
    "bic_nols.svg", "bic_en50.svg", "bic_en100.svg", "bic_ds.svg",
    "bic_xpo.svg", "bic_xpo_l1.svg"
  )
  for (f in svgs) expect_manual_plot_saved(res, f)
  expect_manual_plots_distinct(res, c("bic_default.svg", "bic_ln.svg", "bic_l1.svg", "bic_l1raw.svg"))
  expect_manual_plots_distinct(res, c("bic_en50.svg", "bic_en100.svg"))
  expect_manual_plots_distinct(res, c("bic_xpo.svg", "bic_xpo_l1.svg"))

  expect_true(file.exists(file.path(res$workdir, "bic_data.dta")))
  expect_gt(manual_num(res, "BICDATA_N"), 10)
  expect_gte(manual_num(res, "BICDATA_K"), 2)

  # Verify saved bic_data.dta is readable independently by haven
  bd <- haven::read_dta(file.path(res$workdir, "bic_data.dta"))
  expect_gt(nrow(bd), 10)
  expect_true(any(grepl("bic", names(bd), ignore.case = TRUE)))
})

test_that("bicplot: resample() support after xpo command", {
  code <- '
sysuse auto, clear
xporegress mpg weight, controls(i.foreign i.rep78 headroom turn gear_ratio price trunk length displacement) selection(bic) xfolds(2) resample(2) rseed(123)
bicplot, for(weight) xfold(1) resample(2) saving(bic_xpo_r2.svg, replace)
'
  res <- run_manual_example(code)
  expect_equal(res$status, 0L, info = res$output)
  expect_manual_plot_saved(res, "bic_xpo_r2.svg")
})
