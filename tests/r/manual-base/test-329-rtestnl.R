# Stata 19 Base Reference Manual — testnl
# https://www.stata.com/manuals/rtestnl.pdf
#
# Covers Remarks and examples (Examples 1–3, linear tests, specifying
# constraints, dropped constraints, Manipulability, mtest options, df(#))
# and Stored results (r(df), r(df_r), r(chi2), r(p), r(F), r(mtmethod),
# r(R), r(G), r(mtest)):
#   - Example 1: xtgee + testnl (earnings.dta)
#   - Example 2: probit + test + chained testnl (promotion.dta)
#   - Example 3: explicit pair syntax and chained mtest(b) (promotion.dta)
#   - Manipulability: ratio vs bilinear formulations (promotion.dta)
#   - Specifying constraints, linear tests, dropped constraints, df(#)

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
      'display "B_G=" _b[grade]',
      'display "B_A=" _b[age]',
      'display "B_A2=" _b[c.age#c.age]',
      'display "R_MAT=" el(r(R),1,1)',
      'display "G_1=" el(r(G),1,1)',
      'display "G_2=" el(r(G),1,2)',
      'display "G_3=" el(r(G),1,3)',
      'display "G_4=" el(r(G),1,4)',
      "matrix list r(R)",
      "matrix list r(G)"
    ),
    data = c("earnings")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "GEE\\s+population-averaged\\s+model\\s+Number\\s+of\\s+obs\\s+=\\s+1,326")
  expect_manual_output_match(res, "Group\\s+variable:\\s+idcode\\s+Number\\s+of\\s+groups\\s+=\\s+269")
  expect_manual_output_match(res, "Wald\\s+chi2\\(3\\)\\s+=\\s+327\\.33")
  expect_manual_output_match(res, "Prob\\s+>\\s+chi2\\s+=\\s+0\\.0000")
  expect_manual_row_approx(
    res, "^\\s*grade\\s+",
    c(0.0749686, 0.0066111, 11.34, 0.000, 0.062011, 0.0879261),
    tol = c(1e-6, 1e-6, 1e-2, 1e-3, 1e-6, 1e-6), label = "grade"
  )
  expect_manual_row_approx(
    res, "^\\s*age\\s+",
    c(0.1080806, 0.0235861, 4.58, 0.000, 0.0618526, 0.1543086),
    tol = c(1e-6, 1e-6, 1e-2, 1e-3, 1e-6, 1e-6), label = "age"
  )
  expect_manual_row_approx(
    res, "^\\s*c\\.age#c\\.age\\s+",
    c(-0.0016253, 0.0004739, -3.43, 0.001, -0.0025541, -0.0006966),
    tol = c(1e-6, 1e-6, 1e-2, 1e-3, 1e-6, 1e-6), label = "c.age#c.age"
  )
  expect_manual_row_approx(
    res, "^\\s*_cons\\s+",
    c(-0.8788933, 0.2830899, -3.10, 0.002, -1.433739, -0.3240473),
    tol = c(1e-6, 1e-6, 1e-2, 1e-3, 1e-6, 1e-6), label = "_cons"
  )
  # Constraint echo line + Wald chi2 output (Stata 19 manual p. 5)
  expect_manual_output_match(res, "\\(1\\)\\s+-_b\\[age\\]/\\(2\\*_b\\[c\\.age#c\\.age\\]\\)\\s*=\\s*16\\s*\\+\\s*1/_b\\[grade\\]")
  expect_manual_output_match(res, "chi2\\(1\\)\\s*=\\s*1\\.71")
  expect_manual_output_match(res, "Prob > chi2\\s*=\\s*0\\.1914")
  expect_equal(manual_num(res, "R_DF"), 1)
  expect_true(is.na(manual_num(res, "R_DFR")))
  expect_true(is.na(manual_num(res, "R_F")))
  expect_equal(manual_num(res, "R_CHI2"), 1.71, tolerance = 5e-3, scale = 1)
  expect_equal(manual_num(res, "R_P"), 0.1914, tolerance = 5e-5, scale = 1)
  expect_manual_output_match(res, "r\\(R\\)\\[1,1\\]")
  expect_manual_output_match(res, "r\\(G\\)\\[1,4\\]")

  # Exact analytical verification of r(R) and r(G)
  bg <- manual_num(res, "B_G")
  ba <- manual_num(res, "B_A")
  ba2 <- manual_num(res, "B_A2")
  r_exp <- -ba / (2 * ba2) - (16 + 1 / bg)
  expect_equal(manual_num(res, "R_MAT"), r_exp, tolerance = 1e-6)
  expect_equal(manual_num(res, "G_1"), 1 / (bg^2), tolerance = 1e-4)
  expect_equal(manual_num(res, "G_2"), -1 / (2 * ba2), tolerance = 1e-4)
  expect_equal(manual_num(res, "G_3"), ba / (2 * ba2^2), tolerance = 1e-2)
  expect_equal(manual_num(res, "G_4"), 0, tolerance = 1e-7)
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
  expect_manual_output_match(res, "Note:\\s+1 failure and 2 successes completely determined\\.")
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
  expect_manual_output_match(res, "Note:\\s+1 failure and 2 successes completely determined\\.")

  # All 8 probit coefficient rows (Stata 19 manual p. 7)
  expect_manual_row_approx(
    res, "^\\s*male\\s+",
    c(0.6489974, 0.203739, 3.19, 0.001, 0.2496763, 1.048318),
    tol = c(1e-6, 1e-6, 1e-2, 1e-3, 1e-6, 1e-6), label = "male"
  )
  expect_manual_row_approx(
    res, "^\\s*Female#c\\.yedu\\s+",
    c(0.9730237, 0.1056136, 9.21, 0.000, 0.7660248, 1.180023),
    tol = c(1e-6, 1e-6, 1e-2, 1e-3, 1e-6, 1e-6), label = "Female#c.yedu"
  )
  expect_manual_row_approx(
    res, "^\\s*Male#c\\.yedu\\s+",
    c(1.390517, 0.1527288, 9.10, 0.000, 1.091174, 1.68986),
    tol = c(1e-6, 1e-6, 1e-2, 1e-3, 1e-5, 1e-5), label = "Male#c.yedu"
  )
  expect_manual_row_approx(
    res, "^\\s*Female#c\\.yexp\\s+",
    c(0.4559544, 0.0901169, 5.06, 0.000, 0.2793285, 0.6325803),
    tol = c(1e-6, 1e-6, 1e-2, 1e-3, 1e-6, 1e-6), label = "Female#c.yexp"
  )
  expect_manual_row_approx(
    res, "^\\s*Male#c\\.yexp\\s+",
    c(1.422539, 0.1544255, 9.21, 0.000, 1.11987, 1.725207),
    tol = c(1e-6, 1e-6, 1e-2, 1e-3, 1e-5, 1e-5), label = "Male#c.yexp"
  )
  expect_manual_row_approx(
    res, "^\\s*Female#c\\.yexp2\\s+",
    c(-0.1027149, 0.0573059, -1.79, 0.073, -0.2150325, 0.0096026),
    tol = c(1e-6, 1e-6, 1e-2, 1e-3, 1e-6, 1e-6), label = "Female#c.yexp2"
  )
  expect_manual_row_approx(
    res, "^\\s*Male#c\\.yexp2\\s+",
    c(-0.3749457, 0.1160113, -3.23, 0.001, -0.6023236, -0.1475677),
    tol = c(1e-6, 1e-6, 1e-2, 1e-3, 1e-6, 1e-6), label = "Male#c.yexp2"
  )
  expect_manual_row_approx(
    res, "^\\s*_cons\\s+",
    c(0.9872018, 0.1148215, 8.60, 0.000, 0.7621559, 1.212248),
    tol = c(1e-6, 1e-6, 1e-2, 1e-3, 1e-6, 1e-6), label = "_cons"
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

test_that("testnl: Example 3 chained mtest(b), mtest variants, and df(#)", {
  res <- run_manual_example(
    c(
      'use "promotion.dta"',
      "probit promo male male#c.yedu male#c.yexp male#c.yexp2, nolog",
      "testnl _b[yedu#1.male]/_b[yedu#0.male] = _b[yexp#1.male]/_b[yexp#0.male] = _b[yexp2#1.male]/_b[yexp2#0.male], mtest(b)",
      'display "MT_METHOD=" r(mtmethod)',
      'display "MTB_1C=" %10.6f el(r(mtest),1,1)',
      'display "MTB_1D=" el(r(mtest),1,2)',
      'display "MTB_1P=" %10.6f el(r(mtest),1,3)',
      'display "MTB_2C=" %10.6f el(r(mtest),2,1)',
      'display "MTB_2D=" el(r(mtest),2,2)',
      'display "MTB_2P=" %10.6f el(r(mtest),2,3)',
      "matrix list r(mtest)",
      "testnl _b[yedu#1.male]/_b[yedu#0.male] = _b[yexp#1.male]/_b[yexp#0.male] = _b[yexp2#1.male]/_b[yexp2#0.male], mtest(holm)",
      'display "MTH_METHOD=" r(mtmethod)',
      'display "MTH_1P=" %10.6f el(r(mtest),1,3)',
      'display "MTH_2P=" %10.6f el(r(mtest),2,3)',
      "testnl _b[yedu#1.male]/_b[yedu#0.male] = _b[yexp#1.male]/_b[yexp#0.male] = _b[yexp2#1.male]/_b[yexp2#0.male], mtest(sidak)",
      'display "MTS_METHOD=" r(mtmethod)',
      'display "MTS_1P=" %10.6f el(r(mtest),1,3)',
      'display "MTS_2P=" %10.6f el(r(mtest),2,3)',
      "testnl _b[yedu#1.male]/_b[yedu#0.male] = _b[yexp#1.male]/_b[yexp#0.male] = _b[yexp2#1.male]/_b[yexp2#0.male], mtest(noadjust)",
      'display "MTN_METHOD=" r(mtmethod)',
      'display "MTN_1P=" %10.6f el(r(mtest),1,3)',
      'display "MTN_2P=" %10.6f el(r(mtest),2,3)',
      "testnl _b[yedu#1.male]/_b[yedu#0.male] = _b[yexp#1.male]/_b[yexp#0.male] = _b[yexp2#1.male]/_b[yexp2#0.male], mtest",
      'display "MTD_METHOD=" r(mtmethod)'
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

  expect_equal(manual_num(res, "MTB_1C"), 6.89, tolerance = 5e-3)
  expect_equal(manual_num(res, "MTB_1D"), 1)
  expect_equal(manual_num(res, "MTB_1P"), 0.0173, tolerance = 5e-5)
  expect_equal(manual_num(res, "MTB_2C"), 0.93, tolerance = 5e-3)
  expect_equal(manual_num(res, "MTB_2D"), 1)
  expect_equal(manual_num(res, "MTB_2P"), 0.6713, tolerance = 5e-5)

  # Exact adjustment consistency across holm, sidak, noadjust, default mtest
  p1_raw <- manual_num(res, "MTN_1P")
  p2_raw <- manual_num(res, "MTN_2P")
  expect_identical(manual_tag(res, "MTH_METHOD"), "holm")
  expect_equal(manual_num(res, "MTH_1P"), min(1, 2 * p1_raw), tolerance = 1e-5)
  expect_equal(manual_num(res, "MTH_2P"), min(1, 1 * p2_raw), tolerance = 1e-5)
  expect_identical(manual_tag(res, "MTS_METHOD"), "sidak")
  expect_equal(manual_num(res, "MTS_1P"), 1 - (1 - p1_raw)^2, tolerance = 1e-5)
  expect_equal(manual_num(res, "MTS_2P"), 1 - (1 - p2_raw)^2, tolerance = 1e-5)
  expect_identical(manual_tag(res, "MTN_METHOD"), "noadjust")
  expect_identical(manual_tag(res, "MTD_METHOD"), "noadjust")
  expect_equal(manual_num(res, "MTB_1P"), min(1, 2 * p1_raw), tolerance = 1e-5)
  expect_equal(manual_num(res, "MTB_2P"), min(1, 2 * p2_raw), tolerance = 1e-5)
})

test_that("testnl: df(#) option uses F(df, df_r) reference distribution", {
  res <- run_manual_example(
    c(
      'use "promotion.dta"',
      "probit promo male male#c.yedu male#c.yexp male#c.yexp2, nolog",
      "testnl _b[yedu#1.male]/_b[yedu#0.male] = _b[yexp#1.male]/_b[yexp#0.male], df(100)",
      'display "DF_DF=" r(df)',
      'display "DF_DFR=" r(df_r)',
      'display "DF_F=" %12.8f r(F)',
      'display "DF_P=" %12.8f r(p)'
    ),
    data = c("promotion")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_equal(manual_num(res, "DF_DF"), 1)
  expect_equal(manual_num(res, "DF_DFR"), 100)
  expect_equal(manual_num(res, "DF_F"), 6.8923118, tolerance = 1e-4)
  expect_equal(manual_num(res, "DF_P"), pf(manual_num(res, "DF_F"), 1, 100, lower.tail = FALSE), tolerance = 1e-6)
})

test_that("testnl: auto.dta specifying constraints, linear tests, and r(198) errors", {
  res <- run_manual_example(
    c(
      'use "auto.dta"',
      "regress price mpg weight",
      "testnl _b[mpg]*_b[weight] = 1",
      'display "REG_DF=" r(df)',
      'display "REG_DFR=" r(df_r)',
      'display "REG_F=" %12.8f r(F)',
      'display "REG_P=" %12.8f r(p)',
      "testnl _b[mpg] = 1/_b[weight]",
      'display "INV_F=" %12.8f r(F)',
      'display "INV_P=" %12.8f r(p)',
      "testnl _b[weight]*_b[mpg] = 1",
      'display "ORD_F=" %12.8f r(F)',
      'display "ORD_P=" %12.8f r(p)',
      "test mpg = 0",
      'display "TM1_F=" %12.8f r(F)',
      'display "TM1_P=" %12.8f r(p)',
      "test _b[mpg] = 0",
      'display "TM2_F=" %12.8f r(F)',
      'display "TM2_P=" %12.8f r(p)',
      "capture noisily testnl mpg = 0",
      'display "ERR1_RC=" _rc',
      "capture noisily testnl _b[weight]*mpg = 1",
      'display "ERR2_RC=" _rc'
    )
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  # Verified against R lm(price ~ mpg + weight): F = 0.48012484, p = 0.49062614
  expect_equal(manual_num(res, "REG_DF"), 1)
  expect_equal(manual_num(res, "REG_DFR"), 71)
  expect_equal(manual_num(res, "REG_F"), 0.48012484, tolerance = 1e-6)
  expect_equal(manual_num(res, "REG_P"), 0.49062614, tolerance = 1e-6)
  # Manipulability: _b[mpg] = 1/_b[weight] gives F = 0.33661222, p = 0.56362808
  expect_equal(manual_num(res, "INV_F"), 0.33661222, tolerance = 1e-6)
  expect_equal(manual_num(res, "INV_P"), 0.56362808, tolerance = 1e-6)
  # Commutative product matches identically
  expect_equal(manual_num(res, "ORD_F"), manual_num(res, "REG_F"), tolerance = 1e-7)
  expect_equal(manual_num(res, "ORD_P"), manual_num(res, "REG_P"), tolerance = 1e-7)
  # test mpg = 0 equals test _b[mpg] = 0
  expect_equal(manual_num(res, "TM1_F"), manual_num(res, "TM2_F"), tolerance = 1e-7)
  expect_equal(manual_num(res, "TM1_P"), manual_num(res, "TM2_P"), tolerance = 1e-7)
  # Missing _b[] errors with r(198)
  expect_equal(manual_num(res, "ERR1_RC"), 198)
  expect_equal(manual_num(res, "ERR2_RC"), 198)
  expect_manual_output_match(res, "contains\\s+reference\\s+to\\s+X\\s+rather\\s+than\\s+_b\\[X\\]")
})

test_that("testnl: linear equality matches test (_b[x4] = _b[x1])", {
  res <- run_manual_example(
    c(
      'use "auto.dta"',
      "gen x1 = mpg",
      "gen x2 = weight",
      "gen x3 = length",
      "gen x4 = turn",
      "regress price x1 x2 x3 x4",
      "testnl _b[x4] = _b[x1]",
      'display "NL_DF=" r(df)',
      'display "NL_DFR=" r(df_r)',
      'display "NL_F=" %12.8f r(F)',
      'display "NL_P=" %12.8f r(p)',
      "test _b[x4] = _b[x1]",
      'display "L_DF=" r(df)',
      'display "L_DFR=" r(df_r)',
      'display "L_F=" %12.8f r(F)',
      'display "L_P=" %12.8f r(p)'
    )
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_equal(manual_num(res, "NL_DF"), manual_num(res, "L_DF"))
  expect_equal(manual_num(res, "NL_DFR"), manual_num(res, "L_DFR"))
  expect_equal(manual_num(res, "NL_F"), manual_num(res, "L_F"), tolerance = 1e-6)
  expect_equal(manual_num(res, "NL_P"), manual_num(res, "L_P"), tolerance = 1e-6)
})

test_that("testnl: dropped nonbinding, implied, and contradictory constraints", {
  res <- run_manual_example(
    c(
      'use "auto.dta"',
      "regress price mpg weight",
      "testnl _b[mpg] = _b[mpg]",
      "testnl (_b[mpg]*_b[weight] = 4) (_b[weight] = 2) (_b[mpg] = 2)",
      "testnl (_b[mpg] = 2) (_b[mpg] = 3)",
      "testnl (_b[mpg]*_b[weight] = 4) (_b[weight] = 2) (_b[mpg] = 3)"
    )
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "Constraint\\s+\\(1\\)\\s+dropped")
  expect_manual_output_match(res, "Constraint\\s+\\(3\\)\\s+dropped")
})
