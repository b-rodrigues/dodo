# Stata 19 Survey Data Reference Manual — Survey
# https://www.stata.com/manuals/svysurvey.pdf
#
# Examples 1-14: one-stage & multistage svyset, save/use persistence,
# svydescribe, svy: mean, svy: regress, svy: stcox, svy: tabulate twoway,
# over() + test + estat effects + estat lceffects, svy brr, subpop(),
# direct standardization, poststratification, ml for svy, plus R oracles.

test_that("survey manual 001: examples 1-3 setup, multistage persistence, svydescribe", {
  res <- run_manual_example(
    c(
      'display "EX1"',
      'use "stage5a.dta", clear',
      "svyset su1 [pweight=pw], strata(strata) fpc(fpc1)",
      'display "EX1_STAGES=" r(stages)',
      'display "EX1_WVAR=" r(wvar)',
      'display "EX1_STRATA1=" r(strata1)',
      'display "EX1_SU1=" r(su1)',
      'display "EX1_FPC1=" r(fpc1)',
      'display "EX2"',
      'use "multistage.dta", clear',
      "svyset county [pw=sampwgt], strata(state) fpc(ncounties) || school, fpc(nschools)",
      'save "hs_tmp.dta", replace',
      "clear",
      "describe",
      'use "hs_tmp.dta", clear',
      'display "EX2_QUERY"',
      "svyset",
      'display "EX2_STAGES=" r(stages)',
      'display "EX2_SU2=" r(su2)',
      'display "EX2_FPC2=" r(fpc2)',
      'display "EX3"',
      "svydescribe weight"
    ),
    data = c("stage5a", "multistage")
  )
  expect_identical(res$status, 0L, info = res$output)

  e1 <- manual_section(res, "EX1", "EX2")
  expect_manual_output_match(e1, "Sampling weights:\\s+pw")
  expect_manual_output_match(e1, "Strata 1:\\s+strata")
  expect_manual_output_match(e1, "Sampling unit 1:\\s+su1")
  expect_manual_output_match(e1, "FPC 1:\\s+fpc1")
  expect_manual_num_approx(e1, "EX1_STAGES", 1, tol = 0)

  e2 <- manual_section(res, "EX2_QUERY", "EX3")
  expect_manual_output_match(e2, "Sampling weights:\\s+sampwgt")
  expect_manual_output_match(e2, "Strata 1:\\s+state")
  expect_manual_output_match(e2, "Sampling unit 1:\\s+county")
  expect_manual_output_match(e2, "FPC 1:\\s+ncounties")
  expect_manual_output_match(e2, "Strata 2:\\s+<one>")
  expect_manual_output_match(e2, "Sampling unit 2:\\s+school")
  expect_manual_output_match(e2, "FPC 2:\\s+nschools")
  expect_manual_num_approx(e2, "EX2_STAGES", 2, tol = 0)

  e3 <- manual_section(res, "EX3")
  expect_manual_output_match(e3, "Describing stage 1 sampling units")
  expect_manual_row_approx(e3, "^\\s*1\\s+", c(2, 0, 92, 0, 34, 46.0, 58), tol = 0.05)
  expect_manual_row_approx(e3, "^\\s*50\\s+100\\s+", c(0, 4071, 0, 14, 40.7, 81), tol = 0.1)
})

test_that("survey manual 001: examples 4-5 mean and regress on highschool", {
  res <- run_manual_example(
    c(
      'use "highschool.dta", clear',
      'display "EX4"',
      "svy: mean weight",
      'display "EX4_NSTR=" e(N_strata)',
      'display "EX4_NPSU=" e(N_psu)',
      'display "EX4_N=" e(N)',
      'display "EX4_POP=" %16.4f e(N_pop)',
      'display "EX4_DF=" e(df_r)',
      'display "EX5"',
      "svy: regress weight height",
      'display "EX5_F=" %12.6f e(F)',
      'display "EX5_R2=" %12.6f e(r2)'
    ),
    data = "highschool"
  )
  expect_identical(res$status, 0L, info = res$output)

  e4 <- manual_section(res, "EX4", "EX5")
  expect_manual_num_approx(e4, "EX4_NSTR", 50, tol = 0)
  expect_manual_num_approx(e4, "EX4_NPSU", 100, tol = 0)
  expect_manual_num_approx(e4, "EX4_N", 4071, tol = 0)
  expect_manual_num_approx(e4, "EX4_POP", 8000000, tol = 1)
  expect_manual_num_approx(e4, "EX4_DF", 50, tol = 0)
  expect_manual_row_approx(e4, "^\\s*weight\\s+", c(160.2863, 0.7412512, 158.7974, 161.7751), tol = 1e-3)

  e5 <- manual_section(res, "EX5")
  expect_manual_num_approx(e5, "EX5_F", 593.99, tol = 0.05)
  expect_manual_num_approx(e5, "EX5_R2", 0.2787, tol = 1e-3)
  expect_manual_row_approx(e5, "^\\s*height\\s+", c(0.7163115, 0.0293908, 24.37, 0.000, 0.6572784, 0.7753447), tol = 1e-3)
  expect_manual_row_approx(e5, "^\\s*_cons\\s+", c(-149.6183, 12.57265, -11.90, 0.000, -174.8712, -124.3654), tol = 1e-2)
})

test_that("survey manual 001: example 6 Cox PH on nhefs", {
  res <- run_manual_example(
    c(
      'use "nhefs.dta", clear',
      "svyset psu2 [pw=swgt2], strata(strata2)",
      "stset age_lung_cancer [pw=swgt2], fail(lung_cancer)",
      'display "EX6"',
      "svy: stcox former_smoker smoker male urban1 rural",
      'display "EX6_N=" e(N)',
      'display "EX6_DF=" e(df_r)',
      'display "EX6_F=" %12.6f e(F)'
    ),
    data = "nhefs"
  )
  expect_identical(res$status, 0L, info = res$output)

  e6 <- manual_section(res, "EX6")
  expect_manual_num_approx(e6, "EX6_N", 9149, tol = 0)
  expect_manual_num_approx(e6, "EX6_DF", 70, tol = 0)
  expect_manual_num_approx(e6, "EX6_F", 14.07, tol = 0.1)
  expect_manual_row_approx(e6, "^\\s*former_smoker\\s+", c(2.788113, 0.6205102, 4.61), tol = 1e-2)
  expect_manual_row_approx(e6, "^\\s*smoker\\s+", c(7.849483, 2.593249, 6.24), tol = 2e-2)
  expect_manual_row_approx(e6, "^\\s*male\\s+", c(1.187611, 0.3445315, 0.59), tol = 1e-2)
  expect_manual_row_approx(e6, "^\\s*urban1\\s+", c(0.8035074, 0.3285144, -0.54), tol = 1e-2)
  expect_manual_row_approx(e6, "^\\s*rural\\s+", c(1.581674, 0.5281859, 1.37), tol = 1e-2)
})

test_that("survey manual 001: examples 7-14 tabulate, over/effects, brr, subpop, stdize, poststrata, ml", {
  res <- run_manual_example(
    c(
      'display "EX7"',
      'use "nhanes2b.dta", clear',
      "svy: tabulate race diabetes, row se ci format(%7.4f)",
      'display "EX8"',
      'use "highschool.dta", clear',
      "svy: mean weight, over(sex)",
      "test weight#1.sex - weight#2.sex = 30",
      'display "EX8_F=" %12.6f r(F)',
      'display "EX8_P=" %12.6f r(p)',
      "estat effects",
      "estat lceffects weight#1.sex - weight#2.sex",
      'display "EX10"',
      'use "nhanes2brr.dta", clear',
      "svy brr WtoH = (_b[weight]/_b[height]), nodots: total weight height",
      'display "EX11"',
      'use "highschool.dta", clear',
      "generate male = sex == 1 if !missing(sex)",
      "svy, subpop(male): regress weight height",
      'display "EX11_SUBN=" e(N_sub)',
      'display "EX11_F=" %12.6f e(F)',
      'display "EX12"',
      'use "stdize.dta", clear',
      "generate fpc = 1",
      "svyset, fpc(fpc)",
      "svy: ratio (Bethnal: bgdeaths/bgliving) (Hanover: hsdeaths/hsliving)",
      "svy: ratio (Bethnal: bgdeaths/bgliving) (Hanover: hsdeaths/hsliving), stdize(age) stdweight(bgliving)",
      'display "EX13"',
      'use "poststrata.dta", clear',
      "svyset, poststrata(type) postweight(postwgt) fpc(fpc)",
      "svy: mean totexp",
      "svyset, fpc(fpc)",
      "svy: mean totexp",
      'display "EX14"',
      'use "highschool.dta", clear',
      "program drop _all",
      "program mynormal_lf",
      "  version 19",
      "  args lnf mu lnsigma",
      "  quietly replace `lnf' = ln(normalden($ML_y1,`mu',exp(`lnsigma')))",
      "end",
      "ml model lf mynormal_lf (mu: weight = height) /lnsigma, svy",
      "ml max"
    ),
    data = c("nhanes2b", "highschool", "nhanes2brr", "stdize", "poststrata")
  )
  expect_identical(res$status, 0L, info = res$output)

  e7 <- manual_section(res, "EX7", "EX8")
  expect_manual_output_match(e7, "15\\.0056|15\\.006")
  expect_manual_output_match(e7, "21\\.3483")

  e8 <- manual_section(res, "EX8", "EX10")
  expect_manual_row_approx(e8, "^\\s*Male\\s+", c(175.4809, 1.116802), tol = 1e-3)
  expect_manual_row_approx(e8, "^\\s*Female\\s+", c(146.204, 0.9004157), tol = 1e-3)
  expect_manual_num_approx(e8, "EX8_F", 0.23, tol = 0.02)
  expect_manual_num_approx(e8, "EX8_P", 0.6353, tol = 0.01)

  e10 <- manual_section(res, "EX10", "EX11")
  expect_manual_row_approx(e10, "^\\s*WtoH\\s+", c(0.4268116, 0.0008904), tol = 1e-4)

  e11 <- manual_section(res, "EX11", "EX12")
  expect_manual_num_approx(e11, "EX11_SUBN", 1938, tol = 0)
  expect_manual_num_approx(e11, "EX11_F", 225.38, tol = 0.1)
  expect_manual_row_approx(e11, "^\\s*height\\s+", c(0.7632911, 0.0508432), tol = 1e-3)

  e12 <- manual_section(res, "EX12", "EX13")
  expect_manual_row_approx(e12, "^\\s*Hanover\\s+", c(0.0213384, 0), tol = 1e-5)
  expect_manual_output_match(e12, "0?\\.0266409")

  e13 <- manual_section(res, "EX13", "EX14")
  expect_manual_row_approx(e13, "^\\s*totexp\\s+", c(40.11513, 1.163498), tol = 1e-3)
  expect_manual_output_match(e13, "39\\.7254")
  expect_manual_output_match(e13, "2\\.221747")

  e14 <- manual_section(res, "EX14")
  expect_manual_row_approx(e14, "^\\s*height\\s+", c(0.7163115, 0.0293908), tol = 1e-3)
  expect_manual_row_approx(e14, "^\\s*_cons\\s+", c(-149.6183, 12.57265), tol = 1e-2)
  expect_manual_row_approx(e14, "^\\s*/lnsigma\\s+", c(3.372154, 0.0180777), tol = 1e-3)
})

test_that("survey manual 001: R survey oracle for highschool multistage mean & regress", {
  dhs <- load_svy_dta("highschool")
  dhs$one <- 1
  deshs <- survey::svydesign(
    id = ~county + school,
    strata = ~state + one,
    fpc = ~ncounties + nschools,
    weights = ~sampwgt,
    data = dhs,
    nest = TRUE
  )
  rm <- survey::svymean(~weight, deshs)
  rr <- summary(survey::svyglm(weight ~ height, deshs))$coefficients

  res <- run_manual_example(
    c(
      'use "highschool.dta", clear',
      "svy: mean weight",
      'display "M=" %16.10g _b[weight]',
      'display "MSE=" %16.10g _se[weight]',
      "svy: regress weight height",
      'display "B1=" %16.10g _b[height]',
      'display "SE1=" %16.10g _se[height]',
      'display "B0=" %16.10g _b[_cons]',
      'display "SE0=" %16.10g _se[_cons]'
    ),
    data = "highschool"
  )
  expect_identical(res$status, 0L, info = res$output)
  expect_manual_num_approx(res, "M", as.numeric(coef(rm)), tol = 1e-5)
  expect_manual_num_approx(res, "MSE", as.numeric(survey::SE(rm)), tol = 1e-5)
  expect_manual_num_approx(res, "B1", rr["height", "Estimate"], tol = 1e-6)
  expect_manual_num_approx(res, "SE1", rr["height", "Std. Error"], tol = 1e-5)
  expect_manual_num_approx(res, "B0", rr["(Intercept)", "Estimate"], tol = 1e-4)
  expect_manual_num_approx(res, "SE0", rr["(Intercept)", "Std. Error"], tol = 1e-4)
})
