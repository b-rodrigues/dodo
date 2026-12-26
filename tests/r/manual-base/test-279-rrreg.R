# Stata 19 Base Reference Manual — rreg
# https://www.stata.com/manuals/rrreg.pdf
#
# Covers every runnable offline example in the manual:
#   - Quick start: factor variables i.foreign, tune(8), genwt(), level(99)
#   - Example 1: regress mpg weight foreign, rreg mpg weight foreign (iteration
#     log, header, coef table, stored e() scalars/macros/matrices & r(table))
#   - Technical note: rreg ..., genwt(w), variable label, summarize w, detail,
#     sort w, list make mpg weight w if w <.467, sep(0)
#   - Example 2: rreg mpg (no covariates, iteration log, F(0,73), Prob > F = .),
#     ci means mpg

test_that("rreg: Example 1 OLS comparison, iteration log, estimates, and stored results", {
  res <- run_manual_example(
    c(
      'use "auto.dta", clear',
      "regress mpg weight foreign",
      "rreg mpg weight foreign",
      'display "CMD=" e(cmd)',
      'display "CMDLINE=" e(cmdline)',
      'display "DEPVAR=" e(depvar)',
      'display "TITLE=" e(title)',
      'display "MODEL=" e(model)',
      'display "PROPS=" e(properties)',
      'display "PREDICT=" e(predict)',
      'display "N=" e(N)',
      'display "DFM=" e(df_m)',
      'display "DFR=" e(df_r)',
      'display "MSS=" e(mss)',
      'display "RSS=" e(rss)',
      'display "R2=" e(r2)',
      'display "R2A=" e(r2_a)',
      'display "F=" e(F)',
      'display "RMSE=" e(rmse)',
      'display "RANK=" e(rank)',
      "quietly count if e(sample)",
      'display "ESAMPLE_N=" r(N)',
      "matrix list e(b)",
      "matrix list e(V)",
      "matrix list r(table)"
    )
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)

  # OLS comparison (manual lines 105-116)
  expect_manual_output_match(res, "Number\\s+of\\s+obs\\s*=\\s*74")
  expect_manual_output_match(res, "F\\(2,\\s*71\\)\\s*=\\s*69\\.75")
  expect_manual_output_match(res, "Model\\s+1619\\.2877\\s+2\\s+809\\.643849\\s+Prob\\s+>\\s+F\\s*=\\s+0\\.0000")
  expect_manual_output_match(res, "Residual\\s+824\\.171761\\s+71\\s+11\\.608053\\s+R-squared\\s*=\\s+0\\.6627")
  expect_manual_output_match(res, "Adj\\s+R-squared\\s*=\\s*0\\.6532")
  expect_manual_output_match(res, "Total\\s+2443\\.45946\\s+73\\s+33\\.4720474\\s+Root\\s+MSE\\s*=\\s+3\\.4071")
  expect_manual_row_approx(res, "^\\s*weight\\s+", c(-0.0065879, 0.0006371, -10.34, 0.000, -0.0078583, -0.0053175), tol = c(1e-7, 1e-7, 0.006, 1e-3, 1e-7, 1e-7), label = "OLS weight")
  expect_manual_row_approx(res, "^\\s*foreign\\s+", c(-1.650029, 1.075994, -1.53, 0.130, -3.7955, 0.4954422), tol = c(1e-6, 1e-6, 0.006, 1e-3, 1e-4, 1e-6), label = "OLS foreign")
  expect_manual_row_approx(res, "^\\s*_cons\\s+", c(41.6797, 2.165547, 19.25, 0.000, 37.36172, 45.99768), tol = c(1e-4, 1e-6, 0.006, 1e-3, 1e-5, 1e-5), label = "OLS _cons")

  # rreg iteration log (manual lines 121-128)
  expect_manual_row_approx(res, "Huber\\s+iteration\\s+1:\\s+Maximum\\s+difference\\s+in\\s+weights\\s*=\\s*", c(0.80280176), tol = 1e-6, label = "Huber 1")
  expect_manual_row_approx(res, "Huber\\s+iteration\\s+4:\\s+Maximum\\s+difference\\s+in\\s+weights\\s*=\\s*", c(0.02697328), tol = 1e-6, label = "Huber 4")
  expect_manual_row_approx(res, "Biweight\\s+iteration\\s+5:\\s+Maximum\\s+difference\\s+in\\s+weights\\s*=\\s*", c(0.29186818), tol = 1e-6, label = "Biweight 5")
  expect_manual_row_approx(res, "Biweight\\s+iteration\\s+8:\\s+Maximum\\s+difference\\s+in\\s+weights\\s*=\\s*", c(0.00721325), tol = 1e-6, label = "Biweight 8")

  # rreg header & coefficient table (manual lines 129-137) — tight tolerances matching printed digits
  expect_manual_output_match(res, "Robust\\s+regression\\s+Number\\s+of\\s+obs\\s*=\\s*74")
  expect_manual_row_approx(res, "F\\(\\s*2,\\s*71\\)\\s*=\\s*", c(168.32), tol = 0.006, label = "rreg F")
  expect_manual_output_match(res, "Prob\\s+>\\s+F\\s*=\\s*0\\.0000")
  expect_manual_row_approx(res, "^\\s*weight\\s+", c(-0.0063976, 0.0003718, -17.21, 0.000, -0.007139, -0.0056562), tol = c(1e-7, 1e-7, 0.006, 1e-3, 1e-6, 1e-7), label = "rreg weight")
  expect_manual_row_approx(res, "^\\s*foreign\\s+", c(-3.182639, 0.627964, -5.07, 0.000, -4.434763, -1.930514), tol = c(1e-6, 1e-6, 0.006, 1e-3, 1e-6, 1e-6), label = "rreg foreign")
  expect_manual_row_approx(res, "^\\s*_cons\\s+", c(40.64022, 1.263841, 32.16, 0.000, 38.1202, 43.16025), tol = c(1e-5, 1e-6, 0.006, 1e-3, 1e-4, 1e-5), label = "rreg _cons")

  # Stored results (manual lines 218-253)
  expect_identical(manual_tag(res, "CMD"), "rreg")
  expect_true(grepl("rreg\\s+mpg\\s+weight\\s+foreign", manual_tag(res, "CMDLINE")), info = paste("CMDLINE =", manual_tag(res, "CMDLINE")))
  expect_identical(manual_tag(res, "DEPVAR"), "mpg")
  expect_identical(manual_tag(res, "TITLE"), "Robust regression")
  expect_identical(manual_tag(res, "MODEL"), "ols")
  expect_identical(manual_tag(res, "PROPS"), "b V")
  expect_identical(manual_tag(res, "PREDICT"), "regres_p")
  expect_equal(manual_num(res, "N"), 74)
  expect_equal(manual_num(res, "DFM"), 2)
  expect_equal(manual_num(res, "DFR"), 71)
  expect_equal(manual_num(res, "RANK"), 3)
  expect_equal(manual_num(res, "ESAMPLE_N"), 74)
  expect_gt(manual_num(res, "MSS"), 0)
  expect_gt(manual_num(res, "RSS"), 0)
  expect_gt(manual_num(res, "R2"), 0)
  expect_gt(manual_num(res, "R2A"), 0)
  expect_equal(manual_num(res, "F"), 168.32, tolerance = 0.006)
  expect_gt(manual_num(res, "RMSE"), 0)
  expect_manual_output_match(res, "e\\(b\\)\\[1,3\\]")
  expect_manual_output_match(res, "e\\(V\\)\\[3,3\\]")
  expect_manual_output_match(res, "r\\(table\\)\\[6,3\\]")
})

test_that("rreg: Technical note genwt(w), summarize w detail, sort w, list outliers", {
  res <- run_manual_example(
    c(
      'use "auto.dta", clear',
      "rreg mpg weight foreign, genwt(w)",
      'display "GENWT=" e(genwt)',
      'display "WLABEL=" "`: variable label w\'"',
      "summarize w, detail",
      "sort w",
      "list make mpg weight w if w <.467, sep(0)"
    )
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_identical(manual_tag(res, "GENWT"), "w")
  expect_identical(manual_tag(res, "WLABEL"), "Robust Regression Weight")

  # summarize w, detail (manual lines 151-163)
  expect_manual_output_match(res, "Robust\\s+Regression\\s+Weight")
  expect_manual_row_approx(res, "^\\s*1%\\s+", c(0, 0), tol = 1e-7, label = "w 1%")
  expect_manual_row_approx(res, "^\\s*5%\\s+", c(0.0442957, 0), tol = 1e-6, label = "w 5%")
  expect_manual_row_approx(res, "^\\s*10%\\s+", c(0.4674935, 0, 74), tol = 1e-6, label = "w 10%/Obs")
  expect_manual_row_approx(res, "^\\s*25%\\s+", c(0.8894815, 0.0442957, 74), tol = 1e-6, label = "w 25%/Sum wgt")
  expect_manual_row_approx(res, "^\\s*50%\\s+", c(0.9690193, 0.8509966), tol = 1e-6, label = "w 50%/Mean")
  expect_manual_row_approx(res, "^\\s*75%\\s+", c(0.9949395, 0.9996715), tol = 1e-6, label = "w 75%/largest")
  expect_manual_row_approx(res, "^\\s*90%\\s+", c(0.9989245, 0.9996953, 0.0754299), tol = 1e-6, label = "w 90%/Var")
  expect_manual_row_approx(res, "^\\s*95%\\s+", c(0.9996715, 0.9997343, -2.287952), tol = 1e-5, label = "w 95%/Skew")
  expect_manual_row_approx(res, "^\\s*99%\\s+", c(0.9998585, 0.9998585, 6.874605), tol = 1e-5, label = "w 99%/Kurt")

  # list make mpg weight w if w <.467, sep(0) (manual lines 172-178)
  expect_manual_row_approx(res, "^\\s*1\\.\\s+Datsun\\s+210\\s+", c(35, 2020, 0), tol = 1e-7, label = "Datsun 210")
  expect_manual_row_approx(res, "^\\s*2\\.\\s+Subaru\\s+", c(35, 2050, 0), tol = 1e-7, label = "Subaru")
  expect_manual_row_approx(res, "^\\s*3\\.\\s+VW\\s+Diesel\\s+", c(41, 2040, 0), tol = 1e-7, label = "VW Diesel")
  expect_manual_row_approx(res, "^\\s*4\\.\\s+Plym\\.\\s+Arrow\\s+", c(28, 3260, 0.04429567), tol = 1e-6, label = "Plym. Arrow")
  expect_manual_row_approx(res, "^\\s*5\\.\\s+Cad\\.\\s+Seville\\s+", c(21, 4290, 0.08241943), tol = 1e-6, label = "Cad. Seville")
  expect_manual_row_approx(res, "^\\s*6\\.\\s+Toyota\\s+Corolla\\s+", c(31, 2200, 0.10443129), tol = 1e-6, label = "Toyota Corolla")
  expect_manual_row_approx(res, "^\\s*7\\.\\s+Olds\\s+98\\s+", c(21, 4060, 0.28141296), tol = 1e-6, label = "Olds 98")
})

test_that("rreg: Example 2 intercept-only robust mean and ci means comparison", {
  res <- run_manual_example(
    c(
      'use "auto.dta", clear',
      "rreg mpg",
      "ci means mpg"
    )
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)

  # Iteration log (manual lines 189-193)
  expect_manual_row_approx(res, "Huber\\s+iteration\\s+1:\\s+Maximum\\s+difference\\s+in\\s+weights\\s*=\\s*", c(0.64471879), tol = 1e-6, label = "Ex2 Huber 1")
  expect_manual_row_approx(res, "Biweight\\s+iteration\\s+5:\\s+Maximum\\s+difference\\s+in\\s+weights\\s*=\\s*", c(0.00358606), tol = 1e-6, label = "Ex2 Biweight 5")

  # Header (manual lines 194-196)
  expect_manual_output_match(res, "Robust\\s+regression\\s+Number\\s+of\\s+obs\\s*=\\s*74")
  expect_manual_output_match(res, "F\\(\\s*0,\\s*73\\)\\s*=\\s*0\\.00")
  expect_manual_output_match(res, "Prob\\s+>\\s+F\\s*=\\s*\\.")

  # _cons row (manual line 200)
  expect_manual_row_approx(res, "^\\s*_cons\\s+", c(20.68825, 0.641813, 32.23, 0.000, 19.40912, 21.96738), tol = c(1e-5, 1e-6, 0.006, 1e-3, 1e-5, 1e-5), label = "Ex2 _cons")

  # ci means mpg (manual line 209)
  expect_manual_row_approx(res, "^\\s*mpg\\s+", c(74, 21.2973, 0.6725511, 19.9569, 22.63769), tol = c(0, 1e-4, 1e-6, 1e-4, 1e-5), label = "ci means mpg")
})

test_that("rreg: Quick start factor variable, level(99), and tune(8)", {
  res <- run_manual_example(
    c(
      'use "auto.dta", clear',
      "rreg mpg weight i.foreign",
      "rreg mpg weight i.foreign, level(99)",
      "rreg mpg weight i.foreign, tune(8)"
    )
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "\\[99%\\s+conf\\.\\s+interval\\]")
  expect_manual_row_approx(res, "^\\s*weight\\s+", c(-0.0063976, 0.0003718), tol = c(1e-6, 1e-6), label = "i.foreign weight")
})
