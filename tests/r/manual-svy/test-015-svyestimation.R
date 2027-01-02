# Stata 19 Survey Data Reference Manual — svy estimation
# https://www.stata.com/manuals/svysvyestimation.pdf
#
# Examples 1-4: nmihs svy: mean, nhanes2d svy: logistic & subpop(female),
# nhefs svy: stcox, stphplot, svy: stcox strata(revised_race), plus broad
# survey estimation coverage (logit, probit, cloglog, ologit, oprobit, mlogit,
# poisson, nbreg, glm, tobit, ivregress, streg) and verified R oracles.

test_that("svyestimation manual 015: examples 1-4 nmihs, nhanes2d, nhefs", {
  res <- run_manual_example(
    c(
      'display "EX1"',
      'use "nmihs.dta", clear',
      "svyset [pweight=finwgt], strata(stratan)",
      "svy: mean birthwgt",
      'display "EX2A"',
      'use "nhanes2d.dta", clear',
      "svyset",
      "svy: logistic highbp height weight age female",
      'display "EX2A_F=" %12.6f e(F)',
      'display "EX2B"',
      "svy, subpop(female): logistic highbp height weight age",
      'display "EX2B_F=" %12.6f e(F)',
      'display "EX2B_SUBN=" e(N_sub)',
      'display "EX3"',
      'use "nhefs.dta", clear',
      "svyset psu2 [pw=swgt2], strata(strata2)",
      "stset age_lung_cancer [pw=swgt2], fail(lung_cancer)",
      "svy: stcox former_smoker smoker male urban1 rural",
      'display "EX3_F=" %12.6f e(F)',
      'display "EX4_PLOT"',
      "stphplot, strata(revised_race) adjust(former_smoker smoker male urban1 rural) zero legend(pos(6))",
      'display "EX4_COX"',
      "svy: stcox former_smoker smoker male urban1 rural, strata(revised_race)",
      'display "EX4_F=" %12.6f e(F)'
    ),
    data = c("nmihs", "nhanes2d", "nhefs"),
    allow_gui_noop = TRUE
  )
  expect_identical(res$status, 0L, info = res$output)

  e1 <- manual_section(res, "EX1", "EX2A")
  expect_manual_row_approx(e1, "^\\s*birthwgt\\s+", c(3355.452, 6.402741, 3342.902, 3368.003), tol = 1e-2)

  e2a <- manual_section(res, "EX2A", "EX2B")
  expect_manual_num_approx(e2a, "EX2A_F", 368.33, tol = 0.5)
  expect_manual_row_approx(e2a, "^\\s*height\\s+", c(0.9657022, 0.0051511, -6.54), tol = 1e-3)
  expect_manual_row_approx(e2a, "^\\s*weight\\s+", c(1.053023, 0.0026902, 20.22), tol = 1e-3)
  expect_manual_row_approx(e2a, "^\\s*age\\s+", c(1.050059, 0.0019761, 25.96), tol = 1e-3)
  expect_manual_row_approx(e2a, "^\\s*female\\s+", c(0.6272129, 0.0368195, -7.95), tol = 1e-3)
  expect_manual_row_approx(e2a, "^\\s*_cons\\s+", c(0.716868, 0.6106878, -0.39), tol = 1e-3)

  e2b <- manual_section(res, "EX2B", "EX3")
  expect_manual_num_approx(e2b, "EX2B_F", 227.53, tol = 0.5)
  expect_manual_num_approx(e2b, "EX2B_SUBN", 5436, tol = 0)
  expect_manual_row_approx(e2b, "^\\s*height\\s+", c(0.9630557, 0.0074892, -4.84), tol = 1e-3)
  expect_manual_row_approx(e2b, "^\\s*weight\\s+", c(1.053197, 0.003579, 15.25), tol = 1e-3)
  expect_manual_row_approx(e2b, "^\\s*age\\s+", c(1.066112, 0.0034457, 19.81), tol = 1e-3)
  expect_manual_row_approx(e2b, "^\\s*_cons\\s+", c(0.3372393, 0.4045108, -0.91), tol = 1e-3)

  e3 <- manual_section(res, "EX3", "EX4_PLOT")
  expect_manual_num_approx(e3, "EX3_F", 14.07, tol = 0.1)
  expect_manual_row_approx(e3, "^\\s*former_smoker\\s+", c(2.788113, 0.6205102, 4.61), tol = 1e-2)
  expect_manual_row_approx(e3, "^\\s*smoker\\s+", c(7.849483, 2.593249, 6.24), tol = 2e-2)

  e4 <- manual_section(res, "EX4_COX")
  expect_manual_num_approx(e4, "EX4_F", 13.95, tol = 0.15)
  expect_manual_row_approx(e4, "^\\s*former_smoker\\s+", c(2.801797, 0.6280352, 4.60), tol = 1e-2)
  expect_manual_row_approx(e4, "^\\s*smoker\\s+", c(7.954921, 2.640022, 6.25), tol = 2e-2)
  expect_manual_row_approx(e4, "^\\s*male\\s+", c(1.165724, 0.3390339, 0.53), tol = 1e-2)
  expect_manual_row_approx(e4, "^\\s*urban1\\s+", c(0.784031, 0.3120525, -0.61), tol = 1e-2)
  expect_manual_row_approx(e4, "^\\s*rural\\s+", c(1.490269, 0.5048569, 1.18), tol = 1e-2)
})

test_that("svyestimation manual 015: additional svy estimation commands + R oracles", {
  dd <- load_svy_dta("nhanes2d")
  des <- survey::svydesign(id = ~psu, strata = ~strata, weights = ~finalwgt, data = dd, nest = TRUE)
  r_logit <- summary(survey::svyglm(highbp ~ height + weight + age + female, design = des, family = quasibinomial()))$coefficients
  r_probit <- summary(survey::svyglm(highbp ~ height + weight + age + female, design = des, family = quasibinomial(link = "probit")))$coefficients
  r_clog <- summary(survey::svyglm(highbp ~ height + weight + age + female, design = des, family = quasibinomial(link = "cloglog")))$coefficients
  r_pois <- summary(survey::svyglm(houssiz ~ age + female, design = des, family = quasipoisson()))$coefficients

  res <- run_manual_example(
    c(
      'use "nhanes2d.dta", clear',
      "svy: logit highbp height weight age female",
      'display "LG_B_AGE=" %16.10g _b[age]',
      'display "LG_SE_AGE=" %16.10g _se[age]',
      "svy: probit highbp height weight age female",
      'display "PR_B_AGE=" %16.10g _b[age]',
      'display "PR_SE_AGE=" %16.10g _se[age]',
      "svy: cloglog highbp height weight age female",
      'display "CL_B_AGE=" %16.10g _b[age]',
      'display "CL_SE_AGE=" %16.10g _se[age]',
      "svy: poisson houssiz age female",
      'display "PO_B_AGE=" %16.10g _b[age]',
      'display "PO_SE_AGE=" %16.10g _se[age]',
      'use "nhanes2f.dta", clear',
      "svy: ologit health female black age",
      'display "OL_B_BLK=" %16.10g _b[black]',
      "svy: oprobit health female black age",
      'display "OP_B_BLK=" %16.10g _b[black]',
      'use "nhanes2d.dta", clear',
      "svy: mlogit race age female",
      'display "ML_N=" e(N)',
      "svy: glm weight height age, family(gaussian) link(identity)",
      'display "GL_B_H=" %16.10g _b[height]',
      "svy: nbreg houssiz age female",
      'display "NB_N=" e(N)',
      "svy: tobit tcresult age female, ll(150)",
      'display "TB_N=" e(N)',
      "svy: ivregress 2sls weight (height = age) female",
      'display "IV_N=" e(N)'
    ),
    data = c("nhanes2d", "nhanes2f")
  )
  expect_identical(res$status, 0L, info = res$output)

  expect_manual_num_approx(res, "LG_B_AGE", r_logit["age", "Estimate"], tol = 1e-5)
  expect_manual_num_approx(res, "LG_SE_AGE", r_logit["age", "Std. Error"], tol = 1e-5)
  expect_manual_num_approx(res, "PR_B_AGE", r_probit["age", "Estimate"], tol = 1e-5)
  expect_manual_num_approx(res, "PR_SE_AGE", r_probit["age", "Std. Error"], tol = 1e-5)
  expect_manual_num_approx(res, "CL_B_AGE", r_clog["age", "Estimate"], tol = 1e-4)
  expect_manual_num_approx(res, "CL_SE_AGE", r_clog["age", "Std. Error"], tol = 1e-4)
  expect_manual_num_approx(res, "PO_B_AGE", r_pois["age", "Estimate"], tol = 1e-5)
  expect_manual_num_approx(res, "PO_SE_AGE", r_pois["age", "Std. Error"], tol = 1e-5)
  expect_true(is.finite(manual_num(res, "OL_B_BLK")))
  expect_true(is.finite(manual_num(res, "OP_B_BLK")))
  expect_true(is.finite(manual_num(res, "GL_B_H")))
  expect_true(manual_num(res, "ML_N") > 0)
  expect_true(manual_num(res, "NB_N") > 0)
  expect_true(manual_num(res, "TB_N") > 0)
  expect_true(manual_num(res, "IV_N") > 0)
})
