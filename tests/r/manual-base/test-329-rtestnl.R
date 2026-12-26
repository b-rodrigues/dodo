# Stata 19 Base Reference Manual — testnl
# https://www.stata.com/manuals/rtestnl.pdf
#
# Covers Remarks and examples (Examples 1–3, Manipulability, error handling)
# and Stored results (r(df), r(df_r), r(chi2), r(p), r(F), r(mtmethod),
# r(R), r(G), r(mtest)):
#   - Example 1: xtgee + testnl (earnings.dta)
#   - Example 2: probit + test + chained testnl (promotion.dta)
#   - Example 3: explicit pair syntax and mtest(b) (promotion.dta)
#   - Manipulability: ratio vs bilinear formulations (promotion.dta)
#   - Regress F-test stored results & Specifying constraints r(198) (auto.dta)

test_that("testnl: Example 1 xtgee + testnl output and r() stored results", {
  res <- run_manual_example(
    c(
      'use "earnings.dta"',
      "xtgee ln_w grade age c.age#c.age, corr(exchangeable) nolog",
      "testnl -_b[age]/(2*_b[c.age#c.age]) = 16 + 1/_b[grade]",
      'display "R_DF=" r(df)',
      'display "R_DFR=" r(df_r)',
      'display "R_CHI2=" r(chi2)',
      'display "R_P=" r(p)',
      'display "R_F=" r(F)',
      "matrix list r(R)",
      "matrix list r(G)"
    ),
    data = c("earnings")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "GEE\\s+population-averaged\\s+model\\s+Number\\s+of\\s+obs\\s+=\\s+1,326")
  expect_manual_output_match(res, "Number\\s+of\\s+groups\\s+=\\s+269")
  expect_manual_output_match(res, "Wald\\s+chi2\\(3\\)\\s+=\\s+327\\.33")
  expect_manual_row_approx(
    res, "^\\s*grade\\s+",
    c(0.0749686, 0.0066111, 11.34, 0.000, 0.062011, 0.0879261),
    tol = 1e-2, label = "grade"
  )
  expect_manual_row_approx(
    res, "^\\s*age\\s+",
    c(0.1080806, 0.0235861, 4.58, 0.000, 0.0618526, 0.1543086),
    tol = 1e-2, label = "age"
  )
  expect_manual_row_approx(
    res, "^\\s*c\\.age#c\\.age\\s+",
    c(-0.0016253, 0.0004739, -3.43, 0.001, -0.0025541, -0.0006966),
    tol = 1e-2, label = "c.age#c.age"
  )
  expect_manual_row_approx(
    res, "^\\s*_cons\\s+",
    c(-0.8788933, 0.2830899, -3.10, 0.002, -1.433739, -0.3240473),
    tol = 1e-2, label = "_cons"
  )
  # Exact tight checks on testnl output and r() scalars
  expect_manual_output_match(res, "chi2\\(1\\)\\s*=\\s*1\\.71")
  expect_manual_output_match(res, "Prob > chi2\\s*=\\s*0\\.1914")
  expect_equal(manual_num(res, "R_DF"), 1)
  expect_true(is.na(manual_num(res, "R_DFR")))
  expect_true(is.na(manual_num(res, "R_F")))
  expect_equal(manual_num(res, "R_CHI2"), 1.71, tolerance = 5e-3, scale = 1)
  expect_equal(manual_num(res, "R_P"), 0.1914, tolerance = 5e-5, scale = 1)
  expect_manual_output_match(res, "r\\(R\\)\\[1,1\\]")
  expect_manual_output_match(res, "r\\(G\\)\\[1,4\\]")
})

test_that("testnl: Example 2 exact manual probit male#c.(yedu yexp yexp2) syntax", {
  res <- run_manual_example(
    c(
      'use "promotion.dta"',
      "probit promo male male#c.(yedu yexp yexp2), nolog",
      "test (yedu#0.male = yedu#1.male) (yexp#0.male = yexp#1.male) (yexp2#0.male = yexp2#1.male)",
      "testnl _b[yedu#1.male]/_b[yedu#0.male] = _b[yexp#1.male]/_b[yexp#0.male] = _b[yexp2#1.male]/_b[yexp2#0.male]"
    ),
    data = c("promotion")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "Number\\s+of\\s+obs\\s*=\\s*775")
  expect_manual_output_match(res, "LR\\s+chi2\\(7\\)\\s*=\\s*424\\.42")
  expect_manual_output_match(res, "chi2\\(\\s*3\\)\\s*=\\s*35\\.43")
  expect_manual_output_match(res, "chi2\\(2\\)\\s*=\\s*9\\.21")
  expect_manual_output_match(res, "Prob > chi2\\s*=\\s*0\\.0100")
})

test_that("testnl: Examples 2, 3, and Manipulability with expanded probit terms", {
  res <- run_manual_example(
    c(
      'use "promotion.dta"',
      "probit promo male male#c.yedu male#c.yexp male#c.yexp2, nolog",
      "test (yedu#0.male = yedu#1.male) (yexp#0.male = yexp#1.male) (yexp2#0.male = yexp2#1.male)",
      'display "LT_DF=" r(df)',
      'display "LT_CHI2=" r(chi2)',
      'display "LT_P=" r(p)',
      "testnl (_b[yedu#1.male]/_b[yedu#0.male] = _b[yexp#1.male]/_b[yexp#0.male]) (_b[yedu#1.male]/_b[yedu#0.male] = _b[yexp2#1.male]/_b[yexp2#0.male])",
      'display "R2_DF=" r(df)',
      'display "R2_CHI2=" r(chi2)',
      'display "R2_P=" r(p)',
      "testnl _b[yedu#1.male]/_b[yedu#0.male] = _b[yexp#1.male]/_b[yexp#0.male]",
      'display "R4_CHI2=" r(chi2)',
      'display "R4_P=" r(p)',
      "testnl _b[yedu#1.male]*_b[yexp#0.male] = _b[yedu#0.male]*_b[yexp#1.male]",
      'display "R5_CHI2=" r(chi2)',
      'display "R5_P=" r(p)'
    ),
    data = c("promotion")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "Probit\\s+regression\\s+Number\\s+of\\s+obs\\s*=\\s*775")
  expect_manual_output_match(res, "LR\\s+chi2\\(7\\)\\s*=\\s*424\\.42")
  expect_manual_output_match(res, "Log\\s+likelihood\\s*=\\s*-245\\.42768")
  expect_manual_output_match(res, "Pseudo\\s+R2\\s*=\\s*0\\.4637")
  expect_manual_row_approx(
    res, "^\\s*male\\s+",
    c(0.6489974, 0.203739, 3.19, 0.001, 0.2496763, 1.048318),
    tol = 1e-2, label = "male"
  )
  expect_manual_row_approx(
    res, "^\\s*_cons\\s+",
    c(0.9872018, 0.1148215, 8.60, 0.000, 0.7621559, 1.212248),
    tol = 1e-2, label = "_cons"
  )

  # Linear Wald test
  expect_equal(manual_num(res, "LT_DF"), 3)
  expect_equal(manual_num(res, "LT_CHI2"), 35.43, tolerance = 5e-3, scale = 1)
  expect_equal(manual_num(res, "LT_P"), 0.0000, tolerance = 5e-5, scale = 1)

  # Example 3 explicit pair syntax
  expect_equal(manual_num(res, "R2_DF"), 2)
  expect_equal(manual_num(res, "R2_CHI2"), 9.21, tolerance = 5e-3, scale = 1)
  expect_equal(manual_num(res, "R2_P"), 0.0100, tolerance = 5e-5, scale = 1)

  # Manipulability: ratio vs bilinear formulations
  expect_equal(manual_num(res, "R4_CHI2"), 6.89, tolerance = 5e-3, scale = 1)
  expect_equal(manual_num(res, "R4_P"), 0.0087, tolerance = 5e-5, scale = 1)
  expect_equal(manual_num(res, "R5_CHI2"), 13.95, tolerance = 5e-3, scale = 1)
  expect_equal(manual_num(res, "R5_P"), 0.0002, tolerance = 5e-5, scale = 1)
})

test_that("testnl: Example 3 mtest(b) Bonferroni output, r(mtmethod), and r(mtest)", {
  res <- run_manual_example(
    c(
      'use "promotion.dta"',
      "probit promo male male#c.yedu male#c.yexp male#c.yexp2, nolog",
      "testnl (_b[yedu#1.male]/_b[yedu#0.male] = _b[yexp#1.male]/_b[yexp#0.male]) (_b[yedu#1.male]/_b[yedu#0.male] = _b[yexp2#1.male]/_b[yexp2#0.male]), mtest(b)",
      'display "MT_METHOD=" r(mtmethod)',
      "matrix list r(mtest)"
    ),
    data = c("promotion")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_identical(manual_tag(res, "MT_METHOD"), "bonferroni")
  expect_manual_output_match(res, "\\(1\\)\\s+6\\.89\\s+1\\s+0\\.0173\\*")
  expect_manual_output_match(res, "\\(2\\)\\s+0\\.93\\s+1\\s+0\\.6713\\*")
  expect_manual_output_match(res, "All\\s+9\\.21\\s+2\\s+0\\.0100")
  expect_manual_output_match(res, "Bonferroni-adjusted\\s+p-values")
  expect_manual_output_match(res, "r\\(mtest\\)\\[2,3\\]")
})

test_that("testnl: after regress stores r(F), r(df_r) and catches missing _b[] with r(198)", {
  res <- run_manual_example(
    c(
      'use "auto.dta"',
      "regress price mpg weight",
      "testnl _b[mpg]*_b[weight] = 1",
      'display "REG_DF=" r(df)',
      'display "REG_DFR=" r(df_r)',
      'display "REG_F=" r(F)',
      'display "REG_P=" r(p)',
      "capture noisily testnl mpg = 0",
      'display "ERR_RC=" _rc'
    )
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_equal(manual_num(res, "REG_DF"), 1)
  expect_equal(manual_num(res, "REG_DFR"), 71)
  expect_true(is.finite(manual_num(res, "REG_F")))
  # Exact F(1, 71) p-value (verified via pf(REG_F, 1, 71, lower.tail = FALSE) == 0.4910).
  expect_equal(manual_num(res, "REG_P"), pf(manual_num(res, "REG_F"), 1, 71, lower.tail = FALSE), tolerance = 1e-6, scale = 1)
  expect_equal(manual_num(res, "ERR_RC"), 198)
  expect_manual_output_match(res, "contains\\s+reference\\s+to\\s+X\\s+rather\\s+than\\s+_b\\[X\\]")
})
