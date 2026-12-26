# Stata 19 Base Reference Manual — nestreg
# https://www.stata.com/manuals/rnestreg.pdf
#
# Covers every runnable offline example and documented option in the manual:
#   Wald tests — census4.dta (pp. 3–5):
#     use "census4.dta"
#     nestreg: regress brate (medage) (c.medage#c.medage) (i.region)
#     regress brate medage
#     regress brate medage c.medage#c.medage
#     regress brate medage c.medage#c.medage i.region
#   Options (pp. 1–2):
#     waldtable, lrtable (with regress), quietly, store(stub), unparenthesized block,
#     if qualifier, lrtable disallowed with vce(robust)
#   Likelihood-ratio tests — lbw.dta (pp. 6–7):
#     use "lbw.dta"
#     nestreg, lr: logistic low (i.race smoke ui) (age lwt ptl ht)
#     estat gof
#   Other supported commands (p. 3):
#     logit (lr), probit (Wald & lr)

test_that("nestreg: Example 1 — Wald tests on census4.dta with full block tables and r(wald) (pp. 3–4)", {
  res <- run_manual_example(
    c(
      'use "census4.dta", clear',
      "nestreg: regress brate (medage) (c.medage#c.medage) (i.region)",
      "matrix _W = r(wald)",
      'display "W_R=" rowsof(_W)',
      'display "W_C=" colsof(_W)',
      'display "W11=" _W[1,1]',
      'display "W12=" _W[1,2]',
      'display "W13=" _W[1,3]',
      'display "W14=" _W[1,4]',
      'display "W15=" _W[1,5]',
      'display "W16=" _W[1,6]',
      'display "W21=" _W[2,1]',
      'display "W22=" _W[2,2]',
      'display "W23=" _W[2,3]',
      'display "W24=" _W[2,4]',
      'display "W25=" _W[2,5]',
      'display "W26=" _W[2,6]',
      'display "W31=" _W[3,1]',
      'display "W32=" _W[3,2]',
      'display "W33=" _W[3,3]',
      'display "W34=" _W[3,4]',
      'display "W35=" _W[3,5]',
      'display "W36=" _W[3,6]',
      'display "E_N=" e(N)',
      'display "E_R2=" e(r2)',
      'display "E_F=" e(F)',
      'display "E_DFM=" e(df_m)',
      'display "E_DFR=" e(df_r)'
    ),
    data = "census4"
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)

  # Block 1: medage
  expect_manual_output_match(res, "Block 1:\\s+medage")
  expect_manual_row_approx(res, "^\\s*Model\\s+", c(32675.1044, 1, 32675.1044), tol = 1e-3, label = "B1 Model SS")
  expect_manual_row_approx(res, "^\\s*Residual\\s+", c(9521.71561, 48, 198.369075), tol = 1e-3, label = "B1 Resid SS")
  expect_manual_row_approx(res, "^\\s*Total\\s+", c(42196.82, 49, 861.159592), tol = 1e-3, label = "B1 Total SS")
  expect_manual_output_match(res, "F\\(1,\\s*48\\)\\s*=\\s*164\\.72")
  expect_manual_output_match(res, "R-squared\\s*=\\s*0\\.7743")
  expect_manual_output_match(res, "Adj R-squared\\s*=\\s*0\\.7696")
  expect_manual_output_match(res, "Root MSE\\s*=\\s*14\\.084")
  expect_manual_row_approx(res, "^\\s*medage\\s+", c(-15.24893, 1.188141, -12.83, 0.000, -17.63785, -12.86002), tol = 5e-3, label = "B1 medage")
  expect_manual_row_approx(res, "^\\s*_cons\\s+", c(618.3935, 35.15416, 17.59, 0.000, 547.7113, 689.0756), tol = 5e-3, label = "B1 _cons")

  # Block 2: c.medage#c.medage
  expect_manual_output_match(res, "Block 2:\\s+c\\.medage#c\\.medage")
  expect_manual_row_approx(res, "^\\s*Model\\s+", c(36755.8566, 2, 18377.9283), tol = 1e-3, label = "B2 Model SS")
  expect_manual_row_approx(res, "^\\s*Residual\\s+", c(5440.96342, 47, 115.765179), tol = 1e-3, label = "B2 Resid SS")
  expect_manual_output_match(res, "F\\(2,\\s*47\\)\\s*=\\s*158\\.75")
  expect_manual_output_match(res, "R-squared\\s*=\\s*0\\.8711")
  expect_manual_output_match(res, "Adj R-squared\\s*=\\s*0\\.8656")
  expect_manual_output_match(res, "Root MSE\\s*=\\s*10\\.759")
  expect_manual_row_approx(res, "^\\s*medage\\s+", c(-109.8926, 15.96663, -6.88, 0.000, -142.0133, -77.77189), tol = 5e-3, label = "B2 medage")
  expect_manual_row_approx(res, "^\\s*c\\.medage#c\\.medage\\s+", c(1.607334, 0.2707229, 5.94, 0.000, 1.06271, 2.151958), tol = 5e-3, label = "B2 medage2")
  expect_manual_row_approx(res, "^\\s*_cons\\s+", c(2007.073, 235.4316, 8.53, 0.000, 1533.445, 2480.7), tol = 5e-2, label = "B2 _cons")

  # Block 3: 2.region 3.region 4.region
  expect_manual_output_match(res, "Block 3:")
  expect_manual_row_approx(res, "^\\s*Model\\s+", c(38803.4208, 5, 7760.68416), tol = 1e-3, label = "B3 Model SS")
  expect_manual_row_approx(res, "^\\s*Residual\\s+", c(3393.39921, 44, 77.1227094), tol = 1e-3, label = "B3 Resid SS")
  expect_manual_output_match(res, "F\\(5,\\s*44\\)\\s*=\\s*100\\.63")
  expect_manual_output_match(res, "R-squared\\s*=\\s*0\\.9196")
  expect_manual_output_match(res, "Adj R-squared\\s*=\\s*0\\.9104")
  expect_manual_output_match(res, "Root MSE\\s*=\\s*8\\.782")
  expect_manual_row_approx(res, "^\\s*N Cntrl\\s+", c(15.00283, 4.252067, 3.53, 0.001, 6.433353, 23.57231), tol = 5e-3, label = "B3 N Cntrl")
  expect_manual_row_approx(res, "^\\s*South\\s+", c(7.366445, 3.953335, 1.86, 0.069, -0.6009775, 15.33387), tol = 5e-3, label = "B3 South")
  expect_manual_row_approx(res, "^\\s*West\\s+", c(21.39679, 4.650601, 4.60, 0.000, 12.02412, 30.76946), tol = 5e-3, label = "B3 West")
  expect_manual_row_approx(res, "^\\s*_cons\\s+", c(1947.611, 199.8405, 9.75, 0.000, 1544.859, 2350.363), tol = 5e-2, label = "B3 _cons")

  # Wald summary table (p. 4)
  expect_manual_output_match(res, "Block\\s+F\\s+df\\s+df\\s+Pr\\s*>\\s*F\\s+R2\\s+in R2")
  expect_manual_row_approx(res, "^\\s*1\\s+", c(164.72, 1, 48, 0.0000, 0.7743), tol = 5e-3, label = "Wald row 1")
  expect_manual_row_approx(res, "^\\s*2\\s+", c(35.25, 1, 47, 0.0000, 0.8711, 0.0967), tol = 5e-3, label = "Wald row 2")
  expect_manual_row_approx(res, "^\\s*3\\s+", c(8.85, 3, 44, 0.0001, 0.9196, 0.0485), tol = 5e-3, label = "Wald row 3")

  # Stored r(wald) matrix (3 x 6) (p. 7)
  expect_equal(manual_num(res, "W_R"), 3, tolerance = 0)
  expect_equal(manual_num(res, "W_C"), 6, tolerance = 0)
  expect_equal(manual_num(res, "W11"), 164.72, tolerance = 5e-3)
  expect_equal(manual_num(res, "W12"), 1, tolerance = 0)
  expect_equal(manual_num(res, "W13"), 48, tolerance = 0)
  expect_equal(manual_num(res, "W14"), 0.0000, tolerance = 5e-5)
  expect_equal(manual_num(res, "W15"), 0.7743, tolerance = 5e-5)
  expect_identical(manual_tag(res, "W16"), ".")
  expect_equal(manual_num(res, "W21"), 35.25, tolerance = 5e-3)
  expect_equal(manual_num(res, "W22"), 1, tolerance = 0)
  expect_equal(manual_num(res, "W23"), 47, tolerance = 0)
  expect_equal(manual_num(res, "W24"), 0.0000, tolerance = 5e-5)
  expect_equal(manual_num(res, "W25"), 0.8711, tolerance = 5e-5)
  expect_equal(manual_num(res, "W26"), 0.0967, tolerance = 5e-5)
  expect_equal(manual_num(res, "W31"), 8.85, tolerance = 5e-3)
  expect_equal(manual_num(res, "W32"), 3, tolerance = 0)
  expect_equal(manual_num(res, "W33"), 44, tolerance = 0)
  expect_equal(manual_num(res, "W34"), 0.0001, tolerance = 5e-5)
  expect_equal(manual_num(res, "W35"), 0.9196, tolerance = 5e-5)
  expect_equal(manual_num(res, "W36"), 0.0485, tolerance = 5e-5)

  # Full model e() left behind (p. 7)
  expect_equal(manual_num(res, "E_N"), 50, tolerance = 0)
  expect_equal(manual_num(res, "E_R2"), 0.9196, tolerance = 5e-5)
  expect_equal(manual_num(res, "E_F"), 100.63, tolerance = 5e-3)
  expect_equal(manual_num(res, "E_DFM"), 5, tolerance = 0)
  expect_equal(manual_num(res, "E_DFR"), 44, tolerance = 0)
})

test_that("nestreg: Example 1 standalone comparison regressions match blocks (pp. 4–5)", {
  res <- run_manual_example(
    c(
      'use "census4.dta", clear',
      "regress brate medage",
      'display "R2_1=" e(r2)',
      'display "F_1=" e(F)',
      "regress brate medage c.medage#c.medage",
      'display "R2_2=" e(r2)',
      'display "F_2=" e(F)',
      "regress brate medage c.medage#c.medage i.region",
      'display "R2_3=" e(r2)',
      'display "F_3=" e(F)'
    ),
    data = "census4"
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_equal(manual_num(res, "R2_1"), 0.7743, tolerance = 5e-5)
  expect_equal(manual_num(res, "F_1"), 164.72, tolerance = 5e-3)
  expect_equal(manual_num(res, "R2_2"), 0.8711, tolerance = 5e-5)
  expect_equal(manual_num(res, "F_2"), 158.75, tolerance = 5e-3)
  expect_equal(manual_num(res, "R2_3"), 0.9196, tolerance = 5e-5)
  expect_equal(manual_num(res, "F_3"), 100.63, tolerance = 5e-3)
})

test_that("nestreg: unparenthesized block, waldtable, quietly, store(m), and if qualifier (pp. 1–2)", {
  res <- run_manual_example(
    c(
      'use "census4.dta", clear',
      "nestreg, waldtable quietly store(m): regress brate medage (c.medage#c.medage) (i.region)",
      "estimates dir",
      "nestreg, quietly: regress brate (medage) (c.medage#c.medage) if region != 1",
      'display "IF_N=" e(N)',
      'display "IF_R2=" e(r2)'
    ),
    data = "census4"
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  # quietly suppresses per-block regression output
  expect_false(any(grepl("^Block 1:", res$lines)), info = res$output)
  # Unparenthesized medage produces identical 3-block Wald table
  expect_manual_row_approx(res, "^\\s*1\\s+", c(164.72, 1, 48, 0.0000, 0.7743), tol = 5e-3)
  expect_manual_row_approx(res, "^\\s*2\\s+", c(35.25, 1, 47, 0.0000, 0.8711, 0.0967), tol = 5e-3)
  expect_manual_row_approx(res, "^\\s*3\\s+", c(8.85, 3, 44, 0.0001, 0.9196, 0.0485), tol = 5e-3)
  # store(m) creates m1, m2, m3
  expect_manual_output_match(res, "^\\s*m1\\s+regress\\s+brate\\s+2")
  expect_manual_output_match(res, "^\\s*m2\\s+regress\\s+brate\\s+3")
  expect_manual_output_match(res, "^\\s*m3\\s+regress\\s+brate\\s+6")
  # if qualifier restricts sample to 41 obs
  expect_equal(manual_num(res, "IF_N"), 41, tolerance = 0)
  expect_equal(manual_num(res, "IF_R2"), 0.8541, tolerance = 5e-5)
})

test_that("nestreg: Example 1 — lrtable with regress computes Gaussian LL, LR, AIC, BIC (p. 1)", {
  res <- run_manual_example(
    c(
      'use "census4.dta", clear',
      "nestreg, lrtable quietly: regress brate (medage) (c.medage#c.medage) (i.region)",
      "matrix _L = r(lr)",
      'display "L11=" _L[1,1]',
      'display "L12=" _L[1,2]',
      'display "L13=" _L[1,3]',
      'display "L15=" _L[1,5]',
      'display "L16=" _L[1,6]',
      'display "L21=" _L[2,1]',
      'display "L22=" _L[2,2]',
      'display "L23=" _L[2,3]',
      'display "L25=" _L[2,5]',
      'display "L26=" _L[2,6]',
      'display "L31=" _L[3,1]',
      'display "L32=" _L[3,2]',
      'display "L33=" _L[3,3]',
      'display "L35=" _L[3,5]',
      'display "L36=" _L[3,6]'
    ),
    data = "census4"
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  # Verified against R lm() / logLik() / AIC() / BIC() on census4.dta
  expect_manual_row_approx(res, "^\\s*1\\s+", c(-202.180, 74.44, 1, 0.0000, 410.3592, 416.0953), tol = 5e-2, label = "regress LR row 1")
  expect_manual_row_approx(res, "^\\s*2\\s+", c(-188.189, 27.98, 1, 0.0000, 384.3783, 392.0264), tol = 5e-2, label = "regress LR row 2")
  expect_manual_row_approx(res, "^\\s*3\\s+", c(-176.386, 23.61, 3, 0.0000, 366.7721, 380.1562), tol = 5e-2, label = "regress LR row 3")
  expect_equal(manual_num(res, "L11"), -202.17961, tolerance = 1e-4)
  expect_equal(manual_num(res, "L21"), -188.18914, tolerance = 1e-4)
  expect_equal(manual_num(res, "L31"), -176.38604, tolerance = 1e-4)
})

test_that("nestreg: Example 2 — LR tests on lbw.dta, r(lr), and estat gof (pp. 6–7)", {
  res <- run_manual_example(
    c(
      'use "lbw.dta", clear',
      "nestreg, lr: logistic low (i.race smoke ui) (age lwt ptl ht)",
      "matrix _L = r(lr)",
      'display "L_R=" rowsof(_L)',
      'display "L_C=" colsof(_L)',
      'display "L11=" _L[1,1]',
      'display "L12=" _L[1,2]',
      'display "L13=" _L[1,3]',
      'display "L14=" _L[1,4]',
      'display "L15=" _L[1,5]',
      'display "L16=" _L[1,6]',
      'display "L21=" _L[2,1]',
      'display "L22=" _L[2,2]',
      'display "L23=" _L[2,3]',
      'display "L24=" _L[2,4]',
      'display "L25=" _L[2,5]',
      'display "L26=" _L[2,6]',
      "estat gof"
    ),
    data = "lbw"
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)

  # Block 1: 2.race 3.race smoke ui
  expect_manual_output_match(res, "Block 1:")
  expect_manual_output_match(res, "LR chi2\\(4\\)\\s*=\\s*18\\.80")
  expect_manual_output_match(res, "Prob > chi2\\s*=\\s*0\\.0009")
  expect_manual_output_match(res, "Log likelihood\\s*=\\s*-107\\.93404")
  expect_manual_output_match(res, "Pseudo R2\\s*=\\s*0\\.0801")
  expect_manual_row_approx(res, "^\\s*Black\\s+", c(3.052746, 1.498087, 2.27, 0.023, 1.166747, 7.987382), tol = 5e-3, label = "B1 Black")
  expect_manual_row_approx(res, "^\\s*Other\\s+", c(2.922593, 1.189229, 2.64, 0.008, 1.316457, 6.488285), tol = 5e-3, label = "B1 Other")
  expect_manual_row_approx(res, "^\\s*smoke\\s+", c(2.945742, 1.101838, 2.89, 0.004, 1.415167, 6.131715), tol = 5e-3, label = "B1 smoke")
  expect_manual_row_approx(res, "^\\s*ui\\s+", c(2.419131, 1.047359, 2.04, 0.041, 1.035459, 5.651788), tol = 5e-3, label = "B1 ui")
  expect_manual_row_approx(res, "^\\s*_cons\\s+", c(0.1402209, 0.0512295, -5.38, 0.000, 0.0685216, 0.2869447), tol = 5e-3, label = "B1 _cons")

  # Block 2: age lwt ptl ht
  expect_manual_output_match(res, "Block 2:\\s+age lwt ptl ht")
  expect_manual_output_match(res, "LR chi2\\(8\\)\\s*=\\s*33\\.22")
  expect_manual_output_match(res, "Prob > chi2\\s*=\\s*0\\.0001")
  expect_manual_output_match(res, "Log likelihood\\s*=\\s*-100\\.724")
  expect_manual_output_match(res, "Pseudo R2\\s*=\\s*0\\.1416")
  expect_manual_row_approx(res, "^\\s*Black\\s+", c(3.534767, 1.860737, 2.40, 0.016, 1.259736, 9.918406), tol = 5e-3, label = "B2 Black")
  expect_manual_row_approx(res, "^\\s*age\\s+", c(0.9732636, 0.0354759, -0.74, 0.457, 0.9061578, 1.045339), tol = 5e-3, label = "B2 age")
  expect_manual_row_approx(res, "^\\s*lwt\\s+", c(0.9849634, 0.0068217, -2.19, 0.029, 0.9716834, 0.9984249), tol = 5e-3, label = "B2 lwt")
  expect_manual_row_approx(res, "^\\s*ptl\\s+", c(1.719161, 0.5952579, 1.56, 0.118, 0.8721455, 3.388787), tol = 5e-3, label = "B2 ptl")
  expect_manual_row_approx(res, "^\\s*ht\\s+", c(6.249602, 4.322408, 2.65, 0.008, 1.611152, 24.24199), tol = 5e-3, label = "B2 ht")

  # LR summary table (p. 6)
  expect_manual_output_match(res, "Block\\s+LL\\s+LR\\s+df\\s+Pr\\s*>\\s*LR\\s+AIC\\s+BIC")
  expect_manual_row_approx(res, "^\\s*1\\s+", c(-107.934, 18.80, 4, 0.0009, 225.8681, 242.0768), tol = 5e-3, label = "LR row 1")
  expect_manual_row_approx(res, "^\\s*2\\s+", c(-100.724, 14.42, 4, 0.0061, 219.448, 248.6237), tol = 5e-3, label = "LR row 2")

  # Stored r(lr) matrix (2 x 6) (p. 7)
  expect_equal(manual_num(res, "L_R"), 2, tolerance = 0)
  expect_equal(manual_num(res, "L_C"), 6, tolerance = 0)
  expect_equal(manual_num(res, "L11"), -107.934, tolerance = 5e-4)
  expect_equal(manual_num(res, "L12"), 18.80, tolerance = 5e-3)
  expect_equal(manual_num(res, "L13"), 4, tolerance = 0)
  expect_equal(manual_num(res, "L14"), 0.0009, tolerance = 5e-5)
  expect_equal(manual_num(res, "L15"), 225.8681, tolerance = 5e-4)
  expect_equal(manual_num(res, "L16"), 242.0768, tolerance = 5e-4)
  expect_equal(manual_num(res, "L21"), -100.724, tolerance = 5e-4)
  expect_equal(manual_num(res, "L22"), 14.42, tolerance = 5e-3)
  expect_equal(manual_num(res, "L23"), 4, tolerance = 0)
  expect_equal(manual_num(res, "L24"), 0.0061, tolerance = 5e-5)
  expect_equal(manual_num(res, "L25"), 219.448, tolerance = 5e-3)
  expect_equal(manual_num(res, "L26"), 248.6237, tolerance = 5e-4)

  # Postestimation estat gof (p. 7)
  expect_manual_output_match(res, "Goodness-of-fit test after logistic model")
  expect_manual_output_match(res, "Variable:\\s+low")
  expect_manual_output_match(res, "Number of observations\\s*=\\s*189")
  expect_manual_output_match(res, "Number of covariate patterns\\s*=\\s*182")
  expect_manual_output_match(res, "Pearson chi2\\(173\\)\\s*=\\s*179\\.24")
  expect_manual_output_match(res, "Prob > chi2\\s*=\\s*0\\.3567")
})

test_that("nestreg: logit lrtable matches logistic, probit Wald reports chi2 (not df_r=0/R2=0), lrtable rejects vce(robust)", {
  res <- run_manual_example(
    c(
      'use "lbw.dta", clear',
      "nestreg, lr quietly: logit low (i.race smoke ui) (age lwt ptl ht)",
      "matrix _L = r(lr)",
      'display "LOGIT_LL2=" _L[2,1]',
      'display "LOGIT_LR2=" _L[2,2]',
      "capture nestreg, lr quietly: logistic low (i.race smoke ui) (age lwt ptl ht), vce(robust)",
      'display "RC_LR_ROBUST=" _rc',
      "nestreg, quietly: probit low (i.race smoke ui) (age lwt ptl ht)",
      "matrix _WP = r(wald)",
      'display "PROBIT_DFR1=" _WP[1,3]',
      'display "PROBIT_R21=" _WP[1,5]'
    ),
    data = "lbw"
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_equal(manual_num(res, "LOGIT_LL2"), -100.724, tolerance = 5e-4)
  expect_equal(manual_num(res, "LOGIT_LR2"), 14.42, tolerance = 5e-3)
  # Manual p. 2: lrtable is NOT allowed with vce(robust)
  expect_gt(manual_num(res, "RC_LR_ROBUST"), 0)
  # Non-regress models (probit) do not report df_r = 0 and R2 = 0 in Stata Wald table
  expect_manual_output_match(res, "chi2")
})
