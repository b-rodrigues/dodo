# Stata 19 Multilevel Mixed-Effects Reference Manual — meintreg postestimation
# https://www.stata.com/manuals/memeintregpostestimation.pdf
#
# Worked examples:
# - Example 1: Obtaining conditional and marginal probabilities (mastitis.dta)
# - Example 2: Calculating transformed predictions (mastitis.dta)

test_that("ME manual 013 meintreg postestimation: Examples 1 and 2 mastitis.dta match manual", {
  res <- run_manual_example(
    c(
      'use "mastitis.dta", clear',
      'generate lnleft = ln(left)',
      'generate lnright = ln(right)',
      'meintreg lnleft lnright i.multiparous || farm: || cow:',
      'predict pr_cond, pr(.,log(90))',
      'twoway scatter pr_cond farm, ylabel(0(.1).8) xlabel(1(1)10)',
      'graph export "ex1_pr_cond.svg", replace',
      'predict pr_marg, pr(.,log(90)) marginal',
      'display "TAB_MARG_BEGIN"',
      'tabulate pr_marg multiparous',
      'display "MARGINS_BEGIN"',
      'margins multiparous, predict(pr(.,log(90)))',
      'display "DYDX_BEGIN"',
      'margins, dydx(multiparous) predict(pr(.,log(90)))',
      'predict eta_cond',
      'predict eta_marg, marginal',
      'sort cow',
      'display "ETA_LIST_BEGIN"',
      'list cow multiparous eta_cond eta_marg in 1/8, sepby(cow)',
      'generate time_cond = exp(eta_cond + _b[/var(e.lnleft)]/2)',
      'kdensity time_cond if multiparous == 0, xlabel(0(200)800) name(gr1)',
      'kdensity time_cond if multiparous == 1, xlabel(0(200)800) name(gr2)',
      'graph combine gr1 gr2',
      'graph export "ex2_kdensity.svg", replace',
      'predict xb, xb',
      'generate time_marg = exp(xb + (_b[/var(_cons[farm])] + _b[/var(_cons[farm>cow])] + _b[/var(e.lnleft)])/2)',
      'display "TIME_MARG_BEGIN"',
      'tabulate time_marg multiparous'
    ),
    data = "mastitis"
  )

  expect_identical(res$status, 0L, info = res$output)

  # Note: independent R 7-pt MV-AGHQ exact MLE on mastitis.dta gives b0=5.644110,
  # pr0=.05893072, pr1=.2158336, t0=369.3815, t1=209.1236 (Dodo matches to ~1e-7;
  # Stata 19 stopped on the flat LL=-846.2443 surface ~9e-6 from the exact MLE).
  tm <- manual_section(res, "TAB_MARG_BEGIN", "MARGINS_BEGIN")
  expect_manual_row_approx(tm, "^\\s*\\.0589\\d+", c(40, 0, 40), tol = 0, label = "tab pr_marg 0")
  expect_manual_row_approx(tm, "^\\s*\\.2158\\d+", c(0, 360, 360), tol = 0, label = "tab pr_marg 1")

  mg <- manual_section(res, "MARGINS_BEGIN", "DYDX_BEGIN")
  expect_manual_row_approx(mg, "^\\s*0\\s+", c(0.0589298, 0.0305541, 1.93, 0.054), tol = 2e-3, label = "margins 0")
  expect_manual_row_approx(mg, "^\\s*1\\s+", c(0.2158333, 0.0314158, 6.87, 0.000), tol = 2e-3, label = "margins 1")

  dx <- manual_section(res, "DYDX_BEGIN", "ETA_LIST_BEGIN")
  expect_manual_row_approx(dx, "1\\.multipar", c(0.1569036, 0.0396889, 3.95, 0.000), tol = 2e-3, label = "dydx")

  el <- manual_section(res, "ETA_LIST_BEGIN", "TIME_MARG_BEGIN")
  expect_manual_row_approx(el, "^\\s*1\\.\\s+", c(1, 0, 5.486386, 5.644119), tol = 3e-3, label = "cow 1")
  expect_manual_row_approx(el, "^\\s*5\\.\\s+", c(2, 1, 5.101668, 5.075207), tol = 3e-3, label = "cow 2")

  tmg <- manual_section(res, "TIME_MARG_BEGIN")
  expect_manual_row_approx(tmg, "^\\s*209\\.12\\d+", c(0, 360, 360), tol = 0, label = "time_marg 1")
  expect_manual_row_approx(tmg, "^\\s*369\\.38\\d+", c(40, 0, 40), tol = 0, label = "time_marg 0")

  expect_manual_plot_saved(res, "ex1_pr_cond.svg")
  expect_manual_plot_saved(res, "ex2_kdensity.svg")
})
