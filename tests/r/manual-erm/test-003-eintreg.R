# Stata 19 Extended Regression Models Reference Manual — eintreg / xteintreg
# https://www.stata.com/manuals/ermeintreg.pdf
#
# Worked examples:
# - Example 1b (ermexample1b.pdf): eintreg gpal gpau income, endogenous(hsgpa = income i.hscomp)
# - Example 1c (ermexample1c.pdf): eintreg gpal gpau income, endogenous(hsgpa = income i.hscomp)
#   select(graduate = hsgpa income i.roommate i.program)
# - xteintreg panel model on class10re.dta (interval-censored gpa)

test_that("ERM manual 003 eintreg: Example 1b matches manual", {
  res <- run_manual_example(
    c(
      'use "class10.dta", clear',
      "eintreg gpal gpau income, endogenous(hsgpa = income i.hscomp)",
      'display "E_CMD=" e(cmd)',
      'display "E_N=" %12.0f e(N)',
      'display "E_LL=" %16.10g e(ll)',
      'display "E_CHI2=" %16.10g e(chi2)',
      'display "E_DFM=" %12.0f e(df_m)',
      'display "E_CONVERGED=" %12.0f e(converged)'
    ),
    data = "class10"
  )

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "Extended interval regression\\s+Number of obs\\s*=\\s*1,528")
  expect_manual_output_match(res, "Uncensored\\s*=\\s*0")
  expect_manual_output_match(res, "Left-censored\\s*=\\s*150")
  expect_manual_output_match(res, "Right-censored\\s*=\\s*0")
  expect_manual_output_match(res, "Interval-cens\\.\\s*=\\s*1,378")
  expect_manual_row_approx(res, "Wald chi2\\(2\\)\\s*=", 912.68, tol = 0.2, label = "ex1b Wald chi2")
  expect_manual_row_approx(res, "Log likelihood\\s*=", -1716.9968, tol = 1e-2, label = "ex1b ll")

  expect_manual_row_approx(res, "^\\s*income\\s+", c(0.0551638, 0.0057859, 9.53, 0.000), tol = 1e-3, occurrence = 1L, label = "ex1b gpal income")
  expect_manual_row_approx(res, "^\\s*hsgpa\\s+", c(1.111672, 0.1407083, 7.90, 0.000), tol = 1e-3, label = "ex1b gpal hsgpa")
  expect_manual_row_approx(res, "^\\s*_cons\\s+", c(-0.8180699, 0.4032468, -2.03, 0.042), tol = 2e-3, occurrence = 1L, label = "ex1b gpal _cons")
  expect_manual_row_approx(res, "^\\s*income\\s+", c(0.0356351, 0.0019553, 18.22, 0.000), tol = 1e-3, occurrence = 2L, label = "ex1b hsgpa income")
  expect_manual_row_approx(res, "^\\s*Moderate\\s+", c(-0.1317151, 0.0136277, -9.67, 0.000), tol = 1e-3, label = "ex1b hscomp Moderate")
  expect_manual_row_approx(res, "^\\s*High\\s+", c(-0.2320803, 0.0233633, -9.93, 0.000), tol = 1e-3, label = "ex1b hscomp High")
  expect_manual_row_approx(res, "^\\s*_cons\\s+", c(2.951568, 0.0164465), tol = 1e-3, occurrence = 2L, label = "ex1b hsgpa _cons")
  expect_manual_row_approx(res, "var\\(e\\.gpal\\)", c(0.1354248, 0.0090267), tol = 1e-3, label = "ex1b var gpal")
  expect_manual_row_approx(res, "var\\(e\\.hsgpa\\)", c(0.0591594, 0.0021403), tol = 1e-3, label = "ex1b var hsgpa")
  expect_manual_row_approx(res, "e\\.gpal\\)", c(0.2700108, 0.0897936, 3.01, 0.003), tol = 2e-3, label = "ex1b corr")

  expect_equal(manual_tag(res, "E_CMD"), "eintreg")
  expect_equal(manual_num(res, "E_N"), 1528)
  expect_manual_num_approx(res, "E_LL", -1716.9968, tol = 1e-2)
  expect_manual_num_approx(res, "E_CHI2", 912.68, tol = 0.2)
  expect_equal(manual_num(res, "E_DFM"), 2)
  expect_equal(manual_num(res, "E_CONVERGED"), 1)
})

test_that("ERM manual 003 eintreg: Example 1c matches manual", {
  res <- run_manual_example(
    c(
      'use "class10.dta", clear',
      "eintreg gpal gpau income, endogenous(hsgpa = income i.hscomp) select(graduate = hsgpa income i.roommate i.program)"
    ),
    data = "class10"
  )

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "Extended interval regression\\s+Number of obs\\s*=\\s*2,500")
  expect_manual_output_match(res, "Selected\\s*=\\s*1,528")
  expect_manual_output_match(res, "Nonselected\\s*=\\s*972")
  expect_manual_output_match(res, "Left-censored\\s*=\\s*150")
  expect_manual_output_match(res, "Interval-cens\\.\\s*=\\s*1,378")
  expect_manual_row_approx(res, "Wald chi2\\(2\\)\\s*=", 734.96, tol = 0.5, label = "ex1c Wald chi2")
  expect_manual_row_approx(res, "Log likelihood\\s*=", -2851.3222, tol = 0.05, label = "ex1c ll")

  expect_manual_row_approx(res, "^\\s*income\\s+", c(0.0338548, 0.0075484), tol = 1e-3, occurrence = 1L, label = "ex1c gpal income")
  expect_manual_row_approx(res, "^\\s*hsgpa\\s+", c(1.19378, 0.1443563), tol = 2e-3, occurrence = 1L, label = "ex1c gpal hsgpa")
  expect_manual_row_approx(res, "^\\s*_cons\\s+", c(-0.7895643, 0.3908796), tol = 3e-3, occurrence = 1L, label = "ex1c gpal _cons")
  expect_manual_row_approx(res, "var\\(e\\.gpal\\)", c(0.1753568, 0.0085604), tol = 2e-3, label = "ex1c var gpal")
  expect_manual_row_approx(res, "var\\(e\\.hsgpa\\)", c(0.0685863, 0.0019399), tol = 1e-3, label = "ex1c var hsgpa")
  expect_manual_row_approx(res, "^\\s*e\\.gpal\\)", c(-0.9124422, 0.0327448), tol = 3e-3, occurrence = 1L, label = "ex1c corr graduate, gpal")
  expect_manual_row_approx(res, "^\\s*e\\.gpal\\)", c(0.0534114, 0.0937195), tol = 3e-3, occurrence = 2L, label = "ex1c corr hsgpa, gpal")
  expect_manual_row_approx(res, "e\\.graduate\\)", c(0.2747613, 0.0955172), tol = 3e-3, label = "ex1c corr hsgpa, graduate")
})

test_that("ERM manual 003 eintreg: xteintreg fits panel interval regression", {
  res <- run_manual_example(
    c(
      'use "class10re.dta", clear',
      "xtset collegeid",
      "generate gpal = cond(gpa < 2.0, ., floor(gpa*2)/2) if !missing(gpa)",
      "generate gpau = cond(gpa < 2.0, 2.0, floor(gpa*2)/2 + 0.5) if !missing(gpa)",
      "xteintreg gpal gpau income, endogenous(hsgpa = income i.hscomp, nore)",
      'display "E_CMD=" e(cmd)',
      'display "E_IVAR=" e(ivar)',
      'display "E_NG=" %12.0f e(N_g)',
      'display "E_N=" %12.0f e(N)',
      'display "E_REQUAD=" %12.0f e(n_requad)'
    ),
    data = "class10re"
  )

  expect_identical(res$status, 0L, info = res$output)
  expect_equal(manual_tag(res, "E_CMD"), "xteintreg")
  expect_equal(manual_tag(res, "E_IVAR"), "collegeid")
  expect_equal(manual_num(res, "E_NG"), 100)
  expect_equal(manual_num(res, "E_N"), 1372)
  expect_equal(manual_num(res, "E_REQUAD"), 7)
  expect_manual_output_match(res, "Extended interval regression")
  expect_manual_output_match(res, "Integration method:\\s+mvaghermite")
})
