# Stata 19 Extended Regression Models Reference Manual — eregress / xteregress
# https://www.stata.com/manuals/ermeregress.pdf
#
# Worked examples:
# - Example 1a (ermexample1a.pdf): eregress gpa income, endogenous(hsgpa = income i.hscomp)
# - Example 2a (ermexample2a.pdf): eregress wage c.age##c.age tenure, endogenous(college = i.peduc, probit) vce(robust)
# - Example 2b (ermexample2b.pdf): eregress wage c.age##c.age tenure, extreat(college) vce(robust)
# - Example 2c (ermexample2c.pdf): eregress wage c.age##c.age tenure, entreat(college = i.peduc [, povariance pocorrelation]) vce(robust)
# - Example 7  (ermexample7.pdf):  nlswork xteregress ln_wage age c.age#c.age i.not_smsa 2.race, endogenous(tenure = age c.age#c.age i.union 2.race i.south) vce(robust)
# - Example 8a (ermexample8a.pdf): class10re xteregress gpa income, endogenous(hsgpa = income i.hscomp, nore)
# - Example 8b (ermexample8b.pdf): class10re + select(graduate=hsgpa income i.roommate i.program)

test_that("ERM manual 012 eregress: Example 1a matches manual", {
  res <- run_manual_example(
    c(
      'use "class10.dta", clear',
      "eregress gpa income, endogenous(hsgpa = income i.hscomp)",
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
  expect_manual_output_match(res, "Extended linear regression\\s+Number of obs\\s*=\\s*1,528")
  expect_manual_row_approx(res, "Wald chi2\\(2\\)\\s*=", 1167.79, tol = 0.2, label = "ex1a Wald chi2")
  expect_manual_row_approx(res, "Log likelihood\\s*=", -638.58194, tol = 1e-2, label = "ex1a ll")

  expect_manual_row_approx(res, "^\\s*income\\s+", c(0.0575145, 0.0055174, 10.42, 0.000), tol = 1e-3, occurrence = 1L, label = "ex1a gpa income")
  expect_manual_row_approx(res, "^\\s*hsgpa\\s+", c(1.235868, 0.133686, 9.24, 0.000), tol = 1e-3, label = "ex1a gpa hsgpa")
  expect_manual_row_approx(res, "^\\s*_cons\\s+", c(-1.217141, 0.3828614, -3.18, 0.001), tol = 2e-3, occurrence = 1L, label = "ex1a gpa _cons")
  expect_manual_row_approx(res, "^\\s*income\\s+", c(0.0356403, 0.0019553, 18.23, 0.000), tol = 1e-3, occurrence = 2L, label = "ex1a hsgpa income")
  expect_manual_row_approx(res, "^\\s*Moderate\\s+", c(-0.1310549, 0.0136503, -9.60, 0.000), tol = 1e-3, label = "ex1a hscomp Moderate")
  expect_manual_row_approx(res, "^\\s*High\\s+", c(-0.2331173, 0.0232712, -10.02, 0.000), tol = 1e-3, label = "ex1a hscomp High")
  expect_manual_row_approx(res, "^\\s*_cons\\s+", c(2.951233, 0.0164548), tol = 1e-3, occurrence = 2L, label = "ex1a hsgpa _cons")
  expect_manual_row_approx(res, "var\\(e\\.gpa\\)", c(0.1436991, 0.0083339), tol = 1e-3, label = "ex1a var gpa")
  expect_manual_row_approx(res, "var\\(e\\.hsgpa\\)", c(0.0591597, 0.0021403), tol = 1e-3, label = "ex1a var hsgpa")
  expect_manual_row_approx(res, "e\\.gpa\\)", c(0.2642138, 0.0832669, 3.17, 0.002), tol = 2e-3, label = "ex1a corr")

  expect_equal(manual_tag(res, "E_CMD"), "eregress")
  expect_equal(manual_num(res, "E_N"), 1528)
  expect_manual_num_approx(res, "E_LL", -638.58194, tol = 1e-2)
  expect_manual_num_approx(res, "E_CHI2", 1167.79, tol = 0.2)
  expect_equal(manual_num(res, "E_DFM"), 2)
  expect_equal(manual_num(res, "E_CONVERGED"), 1)
})

test_that("ERM manual 012 eregress: Examples 2a, 2b, and 2c match manual", {
  res <- run_manual_example(
    c(
      'use "wageed.dta", clear',
      'display "EX2A_BEGIN"',
      "eregress wage c.age##c.age tenure, endogenous(college = i.peduc, probit) vce(robust)",
      "tabulate college, summarize(wage)",
      'display "EX2B_BEGIN"',
      "eregress wage c.age##c.age tenure, extreat(college) vce(robust)",
      'display "EX2C1_BEGIN"',
      "eregress wage c.age##c.age tenure, entreat(college = i.peduc) vce(robust)",
      'display "EX2C2_BEGIN"',
      "eregress wage c.age##c.age tenure, entreat(college = i.peduc, povariance pocorrelation) vce(robust)"
    ),
    data = "wageed"
  )

  expect_identical(res$status, 0L, info = res$output)

  ex2a <- manual_section(res, "EX2A_BEGIN", "EX2B_BEGIN")
  expect_manual_output_match(ex2a, "Extended linear regression\\s+Number of obs\\s*=\\s*6,000")
  expect_manual_row_approx(ex2a, "Wald chi2\\(4\\)\\s*=", 7584.74, tol = 2.0, label = "ex2a Wald chi2")
  expect_manual_row_approx(ex2a, "Log pseudolikelihood\\s*=", -18060.164, tol = 0.1, label = "ex2a ll")
  expect_manual_row_approx(ex2a, "^\\s*age\\s+", c(0.4200372, 0.0163312), tol = 1e-3, label = "ex2a age")
  expect_manual_row_approx(ex2a, "^\\s*Yes\\s+", c(5.238087, 0.1721006), tol = 2e-3, occurrence = 1L, label = "ex2a college")
  expect_manual_row_approx(ex2a, "var\\(e\\.wage\\)", c(8.99487, 0.2465919), tol = 5e-3, label = "ex2a var wage")
  expect_manual_row_approx(ex2a, "e\\.wage\\)", c(0.5464027, 0.0286061), tol = 2e-3, label = "ex2a corr")

  ex2b <- manual_section(res, "EX2B_BEGIN", "EX2C1_BEGIN")
  expect_manual_row_approx(ex2b, "Wald chi2\\(8\\)\\s*=", 439363.91, tol = 50.0, label = "ex2b Wald chi2")
  expect_manual_row_approx(ex2b, "Log pseudolikelihood\\s*=", -13989.586, tol = 0.1, label = "ex2b ll")
  expect_manual_row_approx(ex2b, "^\\s*No\\s+", c(0.2454534, 0.0180052), tol = 1e-3, occurrence = 1L, label = "ex2b age No")
  expect_manual_row_approx(ex2b, "^\\s*Yes\\s+", c(0.7042756, 0.0225386), tol = 1e-3, occurrence = 1L, label = "ex2b age Yes")
  expect_manual_row_approx(ex2b, "var\\(e\\.wage\\)", c(6.20477, 0.1152627), tol = 5e-3, label = "ex2b var wage")

  ex2c1 <- manual_section(res, "EX2C1_BEGIN", "EX2C2_BEGIN")
  expect_manual_row_approx(ex2c1, "Wald chi2\\(8\\)\\s*=", 348743.60, tol = 50.0, label = "ex2c1 Wald chi2")
  expect_manual_row_approx(ex2c1, "Log pseudolikelihood\\s*=", -17381.92, tol = 0.1, label = "ex2c1 ll")
  expect_manual_row_approx(ex2c1, "var\\(e\\.wage\\)", c(7.629807, 0.2245651), tol = 5e-3, label = "ex2c1 var wage")
  expect_manual_row_approx(ex2c1, "e\\.wage\\)", c(0.623109, 0.0267317), tol = 2e-3, label = "ex2c1 corr")

  ex2c2 <- manual_section(res, "EX2C2_BEGIN")
  expect_manual_row_approx(ex2c2, "Wald chi2\\(8\\)\\s*=", 104887.19, tol = 50.0, label = "ex2c2 Wald chi2")
  expect_manual_row_approx(ex2c2, "Log pseudolikelihood\\s*=", -17381.319, tol = 0.1, label = "ex2c2 ll")
  expect_manual_row_approx(ex2c2, "^\\s*No\\s+", c(7.46846, 0.2657898), tol = 1e-2, occurrence = 5L, label = "ex2c2 var No")
  expect_manual_row_approx(ex2c2, "^\\s*Yes\\s+", c(7.98125, 0.3990003), tol = 1e-2, occurrence = 5L, label = "ex2c2 var Yes")
  expect_manual_row_approx(ex2c2, "^\\s*No\\s+", c(0.6057846, 0.0374579), tol = 3e-3, occurrence = 6L, label = "ex2c2 corr No")
  expect_manual_row_approx(ex2c2, "^\\s*Yes\\s+", c(0.6518029, 0.0359868), tol = 3e-3, occurrence = 6L, label = "ex2c2 corr Yes")
})

test_that("ERM manual 012 eregress: Example 7 xteregress on nlswork matches manual", {
  res <- run_manual_example(
    c(
      'use "nlswork.dta", clear',
      "xtset",
      "xteregress ln_wage age c.age#c.age i.not_smsa 2.race, endogenous(tenure = age c.age#c.age i.union 2.race i.south) vce(robust)",
      'display "E_CMD=" e(cmd)',
      'display "E_NG=" %12.0f e(N_g)',
      'display "E_IVAR=" e(ivar)'
    ),
    data = "nlswork"
  )

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "Extended linear regression\\s+Number of obs\\s*=\\s*19,007")
  expect_manual_output_match(res, "Group variable:\\s+idcode\\s+Number of groups\\s*=\\s*4,134")
  expect_manual_output_match(res, "adjusted for 4,134 clusters in idcode")
  expect_manual_row_approx(res, "Wald chi2\\(5\\)\\s*=", 384.25, tol = 1.0, label = "ex7 Wald chi2")
  expect_manual_row_approx(res, "Log pseudolikelihood\\s*=", -53601.41, tol = 0.5, label = "ex7 ll")
  expect_manual_row_approx(res, "^\\s*age\\s+", c(0.0161086, 0.0134428), tol = 2e-3, occurrence = 1L, label = "ex7 ln_wage age")
  expect_manual_row_approx(res, "^\\s*tenure\\s+", c(0.2300781, 0.0277646), tol = 2e-3, label = "ex7 ln_wage tenure")
  expect_manual_row_approx(res, "var\\(e\\.ln_w", c(0.3654205, 0.0786259), tol = 5e-3, label = "ex7 var e.ln_wage")
  expect_manual_row_approx(res, "var\\(e\\.tenure\\)", c(6.656475, 0.1285168), tol = 2e-2, label = "ex7 var e.tenure")
  expect_manual_row_approx(res, "e\\.ln_wage\\)", c(-0.9055589, 0.0213219), tol = 3e-3, label = "ex7 corr e")
  expect_manual_row_approx(res, "ln_.*\\[idc.*\\]\\)", c(0.3314414, 0.0736048), tol = 5e-3, label = "ex7 var RE ln_wage")
  expect_manual_row_approx(res, "ten.*\\[idc.*\\]\\)", c(7.593483, 0.3027546), tol = 3e-2, label = "ex7 var RE tenure")
  expect_manual_row_approx(res, "ln_.*\\[idc.*\\]\\)", c(-0.8299334, 0.0421356), tol = 5e-3, occurrence = 2L, label = "ex7 corr RE")

  expect_equal(manual_tag(res, "E_CMD"), "xteregress")
  expect_equal(manual_num(res, "E_NG"), 4134)
  expect_equal(manual_tag(res, "E_IVAR"), "idcode")
})

test_that("ERM manual 012 eregress: Examples 8a and 8b xteregress on class10re match manual", {
  res <- run_manual_example(
    c(
      'use "class10re.dta", clear',
      "xtset collegeid",
      'display "EX8A_BEGIN"',
      "xteregress gpa income, endogenous(hsgpa = income i.hscomp, nore)",
      'display "EX8B_BEGIN"',
      "xteregress gpa income, endogenous(hsgpa = income i.hscomp, nore) select(graduate=hsgpa income i.roommate i.program)"
    ),
    data = "class10re"
  )

  expect_identical(res$status, 0L, info = res$output)

  ex8a <- manual_section(res, "EX8A_BEGIN", "EX8B_BEGIN")
  expect_manual_output_match(ex8a, "Number of obs\\s*=\\s*1,372")
  expect_manual_output_match(ex8a, "Number of groups\\s*=\\s*100")
  expect_manual_row_approx(ex8a, "Wald chi2\\(2\\)\\s*=", 2916.69, tol = 2.0, label = "ex8a Wald chi2")
  expect_manual_row_approx(ex8a, "Log likelihood\\s*=", 44.691511, tol = 0.05, label = "ex8a ll")
  expect_manual_row_approx(ex8a, "^\\s*hsgpa\\s+", c(0.9390929, 0.0781538), tol = 2e-3, label = "ex8a hsgpa")
  expect_manual_row_approx(ex8a, "var\\(e\\.gpa\\)", c(0.0470832, 0.0024655), tol = 1e-3, label = "ex8a var gpa")
  expect_manual_row_approx(ex8a, "e\\.gpa\\)", c(0.1979973, 0.0870885), tol = 3e-3, label = "ex8a corr e")
  expect_manual_row_approx(ex8a, "gpa\\[col", c(0.0633532, 0.0095652), tol = 2e-3, label = "ex8a var RE gpa")

  ex8b <- manual_section(res, "EX8B_BEGIN")
  expect_manual_output_match(ex8b, "Number of obs\\s*=\\s*2,000")
  expect_manual_output_match(ex8b, "Selected\\s*=\\s*1,372")
  expect_manual_output_match(ex8b, "Nonselected\\s*=\\s*628")
  expect_manual_row_approx(ex8b, "Wald chi2\\(2\\)\\s*=", 2498.14, tol = 3.0, label = "ex8b Wald chi2")
  expect_manual_row_approx(ex8b, "Log likelihood\\s*=", -750.03067, tol = 0.1, label = "ex8b ll")
  expect_manual_row_approx(ex8b, "^\\s*hsgpa\\s+", c(0.975956, 0.0719006), tol = 3e-3, occurrence = 1L, label = "ex8b hsgpa")
  expect_manual_row_approx(ex8b, "^\\s*e\\.gpa\\)", c(0.2754647, 0.1003886), tol = 5e-3, occurrence = 1L, label = "ex8b corr graduate,gpa")
  expect_manual_row_approx(ex8b, "^\\s*e\\.gpa\\)", c(0.1905273, 0.081385), tol = 5e-3, occurrence = 2L, label = "ex8b corr hsgpa,gpa")
  expect_manual_row_approx(ex8b, "e\\.graduate\\)", c(0.1534595, 0.1210009), tol = 5e-3, label = "ex8b corr hsgpa,graduate")
  expect_manual_row_approx(ex8b, "gpa\\[col", c(0.0646465, 0.0097678), tol = 3e-3, occurrence = 1L, label = "ex8b var RE gpa")
  expect_manual_row_approx(ex8b, "gra.*\\[col", c(0.9011305, 0.1745683), tol = 1e-2, occurrence = 1L, label = "ex8b var RE graduate")
  expect_manual_row_approx(ex8b, "gpa\\[col", c(0.2599483, 0.1069409), tol = 8e-3, occurrence = 2L, label = "ex8b corr RE")
})
