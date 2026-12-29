# Stata 19 Extended Regression Models Reference Manual — eprobit / xteprobit
# https://www.stata.com/manuals/ermeprobit.pdf
#
# Worked examples:
# - Example 3a (ermexample3a.pdf): eprobit graduate income i.roommate, endogenous(hsgpa = income i.hscomp) vce(robust)
# - Example 3b (ermexample3b.pdf): + entreat(program = i.campus i.scholar income, pocorrelation) vce(robust)
# - Example 4a (ermexample4a.pdf): eprobit attack age bmi i.exercise, select(full = age bmi i.checkup) vce(robust)
# - Example 4b (ermexample4b.pdf): eprobit attack age bmi, select(full = age bmi i.checkup) entreat(exercise = bmi i.gym) vce(robust)
# - Example 5  (ermexample5.pdf):  eprobit attack age bmi, entreat(exintensity = bmi i.gym) vce(robust) + coeflegend
# - xteprobit panel model on class10re.dta

test_that("ERM manual 009 eprobit: Example 3a and 3b match manual", {
  res <- run_manual_example(
    c(
      'use "class10.dta", clear',
      'display "EX3A_BEGIN"',
      "eprobit graduate income i.roommate, endogenous(hsgpa = income i.hscomp) vce(robust)",
      'display "EX3B_BEGIN"',
      "eprobit graduate income i.roommate, endogenous(hsgpa = income i.hscomp) entreat(program = i.campus i.scholar income, pocorrelation) vce(robust)"
    ),
    data = "class10"
  )

  expect_identical(res$status, 0L, info = res$output)

  ex3a <- manual_section(res, "EX3A_BEGIN", "EX3B_BEGIN")
  expect_manual_output_match(ex3a, "Extended probit regression\\s+Number of obs\\s*=\\s*2,500")
  expect_manual_row_approx(ex3a, "Wald chi2\\(3\\)\\s*=", 326.79, tol = 0.5, label = "ex3a Wald chi2")
  expect_manual_row_approx(ex3a, "Log pseudolikelihood\\s*=", -1418.4414, tol = 0.05, label = "ex3a ll")
  expect_manual_row_approx(ex3a, "^\\s*income\\s+", c(0.1597677, 0.0158826), tol = 1e-3, occurrence = 1L, label = "ex3a income")
  expect_manual_row_approx(ex3a, "^\\s*Yes\\s+", c(0.2636312, 0.0563563), tol = 1e-3, label = "ex3a roommate")
  expect_manual_row_approx(ex3a, "^\\s*hsgpa\\s+", c(1.01877, 0.4324788), tol = 2e-3, label = "ex3a hsgpa")
  expect_manual_row_approx(ex3a, "e\\.graduate\\)", c(0.3687006, 0.0919048), tol = 2e-3, label = "ex3a corr")

  ex3b <- manual_section(res, "EX3B_BEGIN")
  expect_manual_output_match(ex3b, "Extended probit regression\\s+Number of obs\\s*=\\s*2,500")
  expect_manual_row_approx(ex3b, "Wald chi2\\(8\\)\\s*=", 335.99, tol = 1.0, label = "ex3b Wald chi2")
  expect_manual_row_approx(ex3b, "Log pseudolikelihood\\s*=", -2792.7433, tol = 0.1, label = "ex3b ll")
  expect_manual_row_approx(ex3b, "^\\s*0\\s+", c(0.1824158, 0.0238431), tol = 2e-3, occurrence = 1L, label = "ex3b income#0")
  expect_manual_row_approx(ex3b, "^\\s*1\\s+", c(0.1865878, 0.0245008), tol = 2e-3, occurrence = 1L, label = "ex3b income#1")
  expect_manual_row_approx(ex3b, "^\\s*0\\s+", c(0.3223659, 0.1492073), tol = 5e-3, occurrence = 4L, label = "ex3b corr prog,grad 0")
  expect_manual_row_approx(ex3b, "^\\s*1\\s+", c(0.4280942, 0.1358716), tol = 5e-3, occurrence = 4L, label = "ex3b corr prog,grad 1")
  expect_manual_row_approx(ex3b, "e\\.program\\)", c(-0.0206714, 0.0264813), tol = 3e-3, label = "ex3b corr hsgpa,prog")
})

test_that("ERM manual 009 eprobit: Example 4a, 4b, and 5 match manual", {
  res <- run_manual_example(
    c(
      'use "heartsm.dta", clear',
      'display "EX4A_BEGIN"',
      "eprobit attack age bmi i.exercise, select(full = age bmi i.checkup) vce(robust)",
      'display "EX4B_BEGIN"',
      "eprobit attack age bmi, select(full = age bmi i.checkup) entreat(exercise = bmi i.gym) vce(robust)",
      'display "EX5_BEGIN"',
      "eprobit attack age bmi, entreat(exintensity = bmi i.gym) vce(robust)",
      'display "EX5_CL_BEGIN"',
      "eprobit, coeflegend"
    ),
    data = "heartsm"
  )

  expect_identical(res$status, 0L, info = res$output)

  ex4a <- manual_section(res, "EX4A_BEGIN", "EX4B_BEGIN")
  expect_manual_output_match(ex4a, "Selected\\s*=\\s*458")
  expect_manual_output_match(ex4a, "Nonselected\\s*=\\s*167")
  expect_manual_row_approx(ex4a, "Wald chi2\\(3\\)\\s*=", 142.85, tol = 0.5, label = "ex4a Wald chi2")
  expect_manual_row_approx(ex4a, "Log pseudolikelihood\\s*=", -408.78452, tol = 0.05, label = "ex4a ll")
  expect_manual_row_approx(ex4a, "^\\s*Yes\\s+", c(-1.438937, 0.1515198), tol = 2e-3, occurrence = 1L, label = "ex4a exercise")
  expect_manual_row_approx(ex4a, "e\\.attack\\)", c(-0.4537026, 0.1636665), tol = 3e-3, label = "ex4a corr")

  ex4b <- manual_section(res, "EX4B_BEGIN", "EX5_BEGIN")
  expect_manual_row_approx(ex4b, "Wald chi2\\(6\\)\\s*=", 111.78, tol = 0.5, label = "ex4b Wald chi2")
  expect_manual_row_approx(ex4b, "Log pseudolikelihood\\s*=", -711.90507, tol = 0.1, label = "ex4b ll")
  expect_manual_row_approx(ex4b, "e\\.attack\\)", c(-0.5338178, 0.1584217), tol = 5e-3, occurrence = 1L, label = "ex4b corr full,attack")
  expect_manual_row_approx(ex4b, "e\\.attack\\)", c(-0.435728, 0.1467897), tol = 5e-3, occurrence = 2L, label = "ex4b corr ex,attack")
  expect_manual_row_approx(ex4b, "e\\.full\\)", c(0.3212358, 0.0928654), tol = 5e-3, label = "ex4b corr ex,full")

  ex5 <- manual_section(res, "EX5_BEGIN", "EX5_CL_BEGIN")
  expect_manual_row_approx(ex5, "Wald chi2\\(9\\)\\s*=", 152.33, tol = 0.5, label = "ex5 Wald chi2")
  expect_manual_row_approx(ex5, "Log pseudolikelihood\\s*=", -728.6686, tol = 0.05, label = "ex5 ll")
  expect_manual_row_approx(ex5, "^\\s*None\\s+", c(0.2118759, 0.0514612), tol = 2e-3, occurrence = 1L, label = "ex5 age None")
  expect_manual_row_approx(ex5, "^\\s*Moderate\\s+", c(0.2338466, 0.0425341), tol = 2e-3, occurrence = 1L, label = "ex5 age Moderate")
  expect_manual_row_approx(ex5, "^\\s*Heavy\\s+", c(0.2346887, 0.0805152), tol = 2e-3, occurrence = 1L, label = "ex5 age Heavy")
  expect_manual_row_approx(ex5, "^\\s*cut1\\s+", c(-3.677846, 0.5537938), tol = 5e-3, label = "ex5 cut1")
  expect_manual_row_approx(ex5, "^\\s*cut2\\s+", c(-2.386538, 0.5372719), tol = 5e-3, label = "ex5 cut2")
  expect_manual_row_approx(ex5, "e\\.attack\\)", c(-0.4722803, 0.1091789), tol = 3e-3, label = "ex5 corr")

  cl <- manual_section(res, "EX5_CL_BEGIN")
  expect_manual_output_match(cl, "_b\\[")
})

test_that("ERM manual 009 eprobit: xteprobit fits panel probit model", {
  res <- run_manual_example(
    c(
      'use "class10re.dta", clear',
      "xtset collegeid",
      "xteprobit graduate income i.roommate, endogenous(hsgpa = income i.hscomp, nore)",
      'display "E_CMD=" e(cmd)',
      'display "E_IVAR=" e(ivar)',
      'display "E_NG=" %12.0f e(N_g)'
    ),
    data = "class10re"
  )

  expect_identical(res$status, 0L, info = res$output)
  expect_equal(manual_tag(res, "E_CMD"), "xteprobit")
  expect_equal(manual_tag(res, "E_IVAR"), "collegeid")
  expect_equal(manual_num(res, "E_NG"), 100)
})
