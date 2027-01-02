# Stata 19 Survey Data Reference Manual — ml for svy
# https://www.stata.com/manuals/svymlforsvy.pdf
#
# Example 1: User-written normal likelihood evaluator with multistage survey
# design on multistage.dta, plus verified R survey oracle.

test_that("mlforsvy manual 008: example 1 user-written mynormal_lf on multistage", {
  res <- run_manual_example(
    c(
      'use "multistage.dta", clear',
      "svyset county [pw=sampwgt], strata(state) fpc(ncounties) || school, fpc(nschools)",
      "program drop _all",
      "program mynormal_lf",
      "  version 19",
      "  args lnf mu lnsigma",
      "  quietly replace `lnf' = ln(normalden($ML_y1,`mu',exp(`lnsigma')))",
      "end",
      "ml model lf mynormal_lf (mu: weight = height) /lnsigma, svy",
      "ml max",
      'display "NSTR=" e(N_strata)',
      'display "NPSU=" e(N_psu)',
      'display "N=" e(N)',
      'display "POP=" %16.2f e(N_pop)',
      'display "DF=" e(df_r)',
      'display "B_H=" %16.10g _b[height]',
      'display "SE_H=" %16.10g _se[height]',
      'display "B_C=" %16.10g _b[_cons]',
      'display "SE_C=" %16.10g _se[_cons]',
      'display "B_LS=" %16.10g _b[/lnsigma]',
      'display "SE_LS=" %16.10g _se[/lnsigma]'
    ),
    data = "multistage"
  )
  expect_identical(res$status, 0L, info = res$output)

  expect_manual_num_approx(res, "NSTR", 50, tol = 0)
  expect_manual_num_approx(res, "NPSU", 100, tol = 0)
  expect_manual_num_approx(res, "N", 4071, tol = 0)
  expect_manual_num_approx(res, "POP", 8000000, tol = 1)
  expect_manual_num_approx(res, "DF", 50, tol = 0)
  expect_manual_num_approx(res, "B_H", 0.7163115, tol = 1e-4)
  expect_manual_num_approx(res, "SE_H", 0.0293908, tol = 1e-4)
  expect_manual_num_approx(res, "B_C", -149.6183, tol = 1e-2)
  expect_manual_num_approx(res, "SE_C", 12.57265, tol = 1e-2)
  expect_manual_num_approx(res, "B_LS", 3.372154, tol = 1e-3)
  expect_manual_num_approx(res, "SE_LS", 0.0180777, tol = 1e-3)
})

test_that("mlforsvy manual 008: R survey oracle matches multistage regression", {
  dhs <- load_svy_dta("multistage")
  dhs$one <- 1
  des <- survey::svydesign(
    id = ~county + school,
    strata = ~state + one,
    fpc = ~ncounties + nschools,
    weights = ~sampwgt,
    data = dhs,
    nest = TRUE
  )
  fit <- summary(survey::svyglm(weight ~ height, des))$coefficients

  res <- run_manual_example(
    c(
      'use "multistage.dta", clear',
      "svyset county [pw=sampwgt], strata(state) fpc(ncounties) || school, fpc(nschools)",
      "program drop _all",
      "program mynormal_lf",
      "  version 19",
      "  args lnf mu lnsigma",
      "  quietly replace `lnf' = ln(normalden($ML_y1,`mu',exp(`lnsigma')))",
      "end",
      "ml model lf mynormal_lf (mu: weight = height) /lnsigma, svy",
      "ml max",
      'display "B_H=" %16.10g _b[height]',
      'display "SE_H=" %16.10g _se[height]'
    ),
    data = "multistage"
  )
  expect_identical(res$status, 0L, info = res$output)
  expect_manual_num_approx(res, "B_H", fit["height", "Estimate"], tol = 1e-5)
  expect_manual_num_approx(res, "SE_H", fit["height", "Std. Error"], tol = 1e-4)
})
