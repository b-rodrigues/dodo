# Stata 19 Survival Analysis Reference Manual — PH plots (interval-censored)
# https://www.stata.com/manuals/stphplotsinterval-censored.pdf
#
# Worked examples:
# - Example 1: PH assumption holds for single covariate inject (idu.dta)
# - Example 2: PH assumption violated for single covariate male (idu.dta)
# - Example 3: PH assumption with multiple covariates via adjustfor() and strata() (idu.dta)
# - Example 4: PH assumption with multiple-event interval-censored data (aric.dta)

test_that("ST manual 007 PH plots (interval-censored): Examples 1-3 idu.dta", {
  res <- run_manual_example(
    c(
      'use "idu.dta", clear',
      'display "EX1_PH_BEGIN"',
      'stintphplot, interval(ltime rtime) by(inject)',
      'graph export "ex1_stintphplot_inject.svg", replace',
      'display "EX1_NP_BEGIN"',
      'stintcoxnp, interval(ltime rtime) by(inject) byopts(style(altleg)) separate',
      'graph export "ex1_stintcoxnp_inject.svg", replace',
      'display "EX2_PH_BEGIN"',
      'stintphplot, interval(ltime rtime) by(male)',
      'graph export "ex2_stintphplot_male.svg", replace',
      'display "EX2_NP_BEGIN"',
      'stintcoxnp, interval(ltime rtime) by(male) byopts(style(altleg)) separate',
      'graph export "ex2_stintcoxnp_male.svg", replace',
      'display "EX3_INJ_BEGIN"',
      'stintphplot, interval(ltime rtime) by(inject) adjustfor(age_mean i.male i.needle i.jail)',
      'graph export "ex3_stintphplot_inject_adj.svg", replace',
      'display "EX3_MALE_BEGIN"',
      'stintphplot, interval(ltime rtime) by(male) adjustfor(age_mean i.needle i.inject i.jail)',
      'graph export "ex3_stintphplot_male_adj.svg", replace',
      'display "EX3_STRAT_BEGIN"',
      'stintphplot, interval(ltime rtime) strata(male) adjustfor(age_mean i.needle i.inject i.jail)',
      'graph export "ex3_stintphplot_male_strata.svg", replace'
    ),
    data = "idu"
  )

  expect_identical(res$status, 0L, info = res$output)

  ex1_ph <- manual_section(res, "EX1_PH_BEGIN", "EX1_NP_BEGIN")
  expect_manual_output_match(ex1_ph, "Computing nonparametric estimates for inject = No")
  expect_manual_output_match(ex1_ph, "Computing nonparametric estimates for inject = Yes")

  ex1_np <- manual_section(res, "EX1_NP_BEGIN", "EX2_PH_BEGIN")
  expect_manual_output_match(ex1_np, "Computing nonparametric estimates")
  expect_manual_output_match(ex1_np, "Computing Cox estimates")

  ex2_ph <- manual_section(res, "EX2_PH_BEGIN", "EX2_NP_BEGIN")
  expect_manual_output_match(ex2_ph, "Computing nonparametric estimates for male = No")
  expect_manual_output_match(ex2_ph, "Computing nonparametric estimates for male = Yes")

  ex2_np <- manual_section(res, "EX2_NP_BEGIN", "EX3_INJ_BEGIN")
  expect_manual_output_match(ex2_np, "Computing nonparametric estimates")
  expect_manual_output_match(ex2_np, "Computing Cox estimates")

  ex3_inj <- manual_section(res, "EX3_INJ_BEGIN", "EX3_MALE_BEGIN")
  expect_manual_output_match(ex3_inj, "Fitting Cox model with covariates from option adjustfor\\(\\)")
  expect_manual_output_match(ex3_inj, "for inject = No")
  expect_manual_output_match(ex3_inj, "for inject = Yes")

  ex3_male <- manual_section(res, "EX3_MALE_BEGIN", "EX3_STRAT_BEGIN")
  expect_manual_output_match(ex3_male, "for male = No")
  expect_manual_output_match(ex3_male, "for male = Yes")

  ex3_strat <- manual_section(res, "EX3_STRAT_BEGIN")
  expect_manual_output_match(ex3_strat, "Fitting Cox model stratified on male with covariates from option adjustfor\\(\\)")

  plots <- c(
    "ex1_stintphplot_inject.svg",
    "ex1_stintcoxnp_inject.svg",
    "ex2_stintphplot_male.svg",
    "ex2_stintcoxnp_male.svg",
    "ex3_stintphplot_inject_adj.svg",
    "ex3_stintphplot_male_adj.svg",
    "ex3_stintphplot_male_strata.svg"
  )
  for (p in plots) expect_manual_plot_saved(res, p)
  expect_manual_plots_distinct(res, plots)
})

test_that("ST manual 007 PH plots (interval-censored): Example 4 aric.dta multiple-event data", {
  res <- run_manual_example(
    c(
      'use "aric.dta", clear',
      'display "EX4_BEGIN"',
      'stintphplot if event == 1, interval(ltime rtime) by(male) adjustfor(age i.community i.race bmi glucose sysbp diabp)',
      'graph export "ex4_stintphplot_ev1_male.svg", replace'
    ),
    data = "aric"
  )

  expect_identical(res$status, 0L, info = res$output)

  ex4 <- manual_section(res, "EX4_BEGIN")
  expect_manual_output_match(ex4, "Fitting Cox model with covariates from option adjustfor\\(\\)")
  expect_manual_output_match(ex4, "for male = No")
  expect_manual_output_match(ex4, "for male = Yes")
  expect_manual_plot_saved(res, "ex4_stintphplot_ev1_male.svg")
})
