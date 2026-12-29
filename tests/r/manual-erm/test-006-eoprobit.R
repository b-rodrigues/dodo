# Stata 19 Extended Regression Models Reference Manual — eoprobit / xteoprobit
# https://www.stata.com/manuals/ermeoprobit.pdf
#
# Worked examples:
# - Example 6a (ermexample6a.pdf): eoprobit health i.exercise grade, entreat(insured = grade i.workschool) vce(robust)
# - Example 6b (ermexample6b.pdf): eoprobit health i.exercise c.grade, entreat(insured = grade i.workschool) select(select = i.insured i.regcheck) vce(robust)
# - Example 9  (ermexample9.pdf):  xtset personid year; xteoprobit health exercise grade, entreat(insured = grade i.workschool) vce(robust)

test_that("ERM manual 006 eoprobit: Example 6a matches manual", {
  res <- run_manual_example(
    c(
      'use "womenhlth.dta", clear',
      "eoprobit health i.exercise grade, entreat(insured = grade i.workschool) vce(robust)",
      'display "E_CMD=" e(cmd)',
      'display "E_N=" %12.0f e(N)',
      'display "E_KCAT1=" %12.0f e(k_cat1)'
    ),
    data = "womenhlth"
  )

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "Extended ordered probit regression\\s+Number of obs\\s*=\\s*6,000")
  expect_manual_row_approx(res, "Wald chi2\\(4\\)\\s*=", 516.93, tol = 0.5, label = "ex6a Wald chi2")
  expect_manual_row_approx(res, "Log pseudolikelihood\\s*=", -9105.4376, tol = 0.05, label = "ex6a ll")

  expect_manual_row_approx(res, "^\\s*Yes#No\\s+", c(0.5296149, 0.0619049), tol = 1e-3, label = "ex6a Yes#No")
  expect_manual_row_approx(res, "^\\s*Yes#Yes\\s+", c(0.5190249, 0.033872), tol = 1e-3, label = "ex6a Yes#Yes")
  expect_manual_row_approx(res, "^\\s*No\\s+", c(0.1079014, 0.0250326), tol = 1e-3, occurrence = 1L, label = "ex6a grade No")
  expect_manual_row_approx(res, "^\\s*Yes\\s+", c(0.1296456, 0.0107428), tol = 1e-3, occurrence = 1L, label = "ex6a grade Yes")
  expect_manual_row_approx(res, "^\\s*grade\\s+", c(0.3060024, 0.0100506), tol = 1e-3, label = "ex6a insured grade")
  expect_manual_row_approx(res, "^\\s*_cons\\s+", c(-3.592452, 0.1348431), tol = 2e-3, label = "ex6a insured _cons")
  expect_manual_row_approx(res, "^\\s*No\\s+", c(0.6282326, 0.2393499), tol = 2e-3, occurrence = 2L, label = "ex6a cut1 No")
  expect_manual_row_approx(res, "^\\s*Yes\\s+", c(-0.7255086, 0.2470598), tol = 2e-3, occurrence = 3L, label = "ex6a cut1 Yes")
  expect_manual_row_approx(res, "e\\.health\\)", c(0.3414241, 0.0940374, 3.63, 0.000), tol = 3e-3, label = "ex6a corr")

  expect_equal(manual_tag(res, "E_CMD"), "eoprobit")
  expect_equal(manual_num(res, "E_N"), 6000)
  expect_equal(manual_num(res, "E_KCAT1"), 5)
})

test_that("ERM manual 006 eoprobit: Example 6b matches manual", {
  res <- run_manual_example(
    c(
      'use "womenhlth.dta", clear',
      "eoprobit health i.exercise c.grade, entreat(insured = grade i.workschool) select(select = i.insured i.regcheck) vce(robust)"
    ),
    data = "womenhlth"
  )

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "Extended ordered probit regression\\s+Number of obs\\s*=\\s*6,000")
  expect_manual_output_match(res, "Selected\\s*=\\s*4,693")
  expect_manual_output_match(res, "Nonselected\\s*=\\s*1,307")
  expect_manual_row_approx(res, "Wald chi2\\(4\\)\\s*=", 367.30, tol = 1.0, label = "ex6b Wald chi2")
  expect_manual_row_approx(res, "Log pseudolikelihood\\s*=", -9806.1189, tol = 0.2, label = "ex6b ll")

  expect_manual_row_approx(res, "^\\s*Yes#No\\s+", c(0.4169984, 0.0851131), tol = 3e-3, label = "ex6b Yes#No")
  expect_manual_row_approx(res, "^\\s*Yes#Yes\\s+", c(0.5399986, 0.037546), tol = 3e-3, label = "ex6b Yes#Yes")
  expect_manual_row_approx(res, "e\\.health\\)", c(0.496699, 0.0990366), tol = 5e-3, occurrence = 1L, label = "ex6b corr select, health")
  expect_manual_row_approx(res, "e\\.health\\)", c(0.4032487, 0.121518), tol = 5e-3, occurrence = 2L, label = "ex6b corr insured, health")
  expect_manual_row_approx(res, "e\\.select\\)", c(0.2661948, 0.0555596), tol = 5e-3, label = "ex6b corr insured, select")
})

test_that("ERM manual 006 eoprobit: Example 9 xteoprobit matches manual", {
  res <- run_manual_example(
    c(
      'use "womenhlthre.dta", clear',
      "xtset personid year",
      "xteoprobit health exercise grade, entreat(insured = grade i.workschool) vce(robust)",
      'display "E_CMD=" e(cmd)',
      'display "E_NG=" %12.0f e(N_g)',
      'display "E_IVAR=" e(ivar)'
    ),
    data = "womenhlthre"
  )

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "Extended ordered probit regression\\s+Number of obs\\s*=\\s*7,200")
  expect_manual_output_match(res, "Group variable:\\s+personid\\s+Number of groups\\s*=\\s*1,800")
  expect_manual_output_match(res, "Integration method:\\s+mvaghermite\\s+Integration pts\\.\\s*=\\s*7")
  expect_manual_output_match(res, "adjusted for 1,800 clusters in personid")
  expect_manual_row_approx(res, "Wald chi2\\(4\\)\\s*=", 404.14, tol = 1.0, label = "ex9 Wald chi2")
  expect_manual_row_approx(res, "Log pseudolikelihood\\s*=", -12256.465, tol = 0.2, label = "ex9 ll")

  expect_manual_row_approx(res, "^\\s*No\\s+", c(0.356811, 0.0521592), tol = 3e-3, occurrence = 1L, label = "ex9 exercise No")
  expect_manual_row_approx(res, "^\\s*Yes\\s+", c(0.4929456, 0.0360086), tol = 3e-3, occurrence = 1L, label = "ex9 exercise Yes")
  expect_manual_row_approx(res, "^\\s*No\\s+", c(0.0970783, 0.0198281), tol = 3e-3, occurrence = 2L, label = "ex9 grade No")
  expect_manual_row_approx(res, "^\\s*Yes\\s+", c(0.130956, 0.0114576), tol = 3e-3, occurrence = 2L, label = "ex9 grade Yes")
  expect_manual_row_approx(res, "e\\.health\\)", c(0.3783935, 0.0770755), tol = 5e-3, label = "ex9 corr obs")
  expect_manual_row_approx(res, "hea.*\\[per.*\\]\\)", c(0.379062, 0.0284741), tol = 5e-3, label = "ex9 var RE health")
  expect_manual_row_approx(res, "ins.*\\[per.*\\]\\)", c(0.2436723, 0.0354709), tol = 5e-3, label = "ex9 var RE insured")
  expect_manual_row_approx(res, "hea.*\\[per.*\\]\\)", c(0.3251756, 0.0721159), tol = 5e-3, occurrence = 2L, label = "ex9 corr RE")

  expect_equal(manual_tag(res, "E_CMD"), "xteoprobit")
  expect_equal(manual_num(res, "E_NG"), 1800)
  expect_equal(manual_tag(res, "E_IVAR"), "personid")
})
