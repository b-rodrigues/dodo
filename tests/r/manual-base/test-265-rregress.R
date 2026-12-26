# Stata 19 Base Reference Manual — regress
# https://www.stata.com/manuals/rregress.pdf
#
# Covers all runnable examples 1–8:
#   Ex 1: regress mpg weight foreign (auto.dta)
#   Ex 2: generate gp100m = 100/mpg; regress gp100m weight foreign
#   Ex 3: regress, beta
#   Ex 4: noconstant, hascons, hascons false, bn.foreign collinearity
#   Ex 5: gpmw, vce(robust), tabulate foreign, summarize(gpmw)
#   Ex 6: vce(hc2), vce(hc3)
#   Ex 7: regsmpl.dta OLS, vce(cluster id), xtreg re/fe, hausman, multiway cluster
#   Ex 8: census9.dta [aweight=pop], testparm i.region
# (Technical note lines `regress y x1 x2 [aweight=n]` and `[aweight=1/a]` have no dataset/output.)

test_that("regress: examples 1-3 baseline, transformed depvar, and beta replay", {
  res <- run_manual_example(
    c(
      'use "auto.dta", clear',
      "regress mpg weight foreign",
      "generate gp100m = 100/mpg",
      "regress gp100m weight foreign",
      "regress, beta"
    )
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "Model\\s+1619\\.2877\\s+2\\s+809\\.643849\\s+Prob\\s+>\\s+F\\s+=\\s+0\\.0000")
  expect_manual_output_match(res, "Residual\\s+824\\.171761\\s+71\\s+11\\.608053\\s+R-squared\\s+=\\s+0\\.6627")
  expect_manual_row_approx(res, "^\\s*weight\\s+", c(-0.0065879, 0.0006371, -10.34, 0.000, -0.0078583, -0.0053175), tol = 1e-5)
  expect_manual_row_approx(res, "^\\s*foreign\\s+", c(-1.650029, 1.075994, -1.53, 0.130, -3.7955, 0.4954422), tol = 1e-5)
  expect_manual_row_approx(res, "^\\s*_cons\\s+", c(41.6797, 2.165547, 19.25, 0.000, 37.36172, 45.99768), tol = 1e-4)

  expect_manual_output_match(res, "F\\(\\s*2,\\s*71\\)\\s*=\\s*113\\.97")
  expect_manual_output_match(res, "R-squared\\s*=\\s*0\\.7625")
  expect_manual_row_approx(res, "^\\s*weight\\s+", c(0.0016254, 0.0001183, 13.74, 0.000, 0.0013896, 0.0018612), tol = 1e-5)
  expect_manual_row_approx(res, "^\\s*foreign\\s+", c(0.6220535, 0.1997381, 3.11, 0.003, 0.2237871, 1.02032), tol = 1e-5)
  expect_manual_row_approx(res, "^\\s*_cons\\s+", c(-0.0734839, 0.4019932, -0.18, 0.855, -0.8750354, 0.7280677), tol = 1e-5)

  expect_manual_output_match(res, "\\bBeta\\b")
  expect_manual_row_approx(res, "^\\s*weight\\s+", c(0.0016254, 0.0001183, 13.74, 0.000, 0.9870255), tol = 1e-5)
  expect_manual_row_approx(res, "^\\s*foreign\\s+", c(0.6220535, 0.1997381, 3.11, 0.003, 0.2236673), tol = 1e-5)
})

test_that("regress: example 4 noconstant, hascons, and bn.foreign", {
  res <- run_manual_example(
    c(
      'use "auto.dta", clear',
      "regress weight length, noconstant",
      "regress weight length bn.foreign, hascons",
      "regress weight length bn.foreign, noconstant",
      "regress weight length, hascons",
      "regress weight length bn.foreign"
    )
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "F\\(\\s*1,\\s*73\\)\\s*=\\s*3450\\.13")
  expect_manual_output_match(res, "R-squared\\s*=\\s*0\\.9793")
  expect_manual_row_approx(res, "^\\s*length\\s+", c(16.29829, 0.2774752, 58.74, 0.000, 15.74528, 16.8513), tol = 1e-3)

  expect_manual_output_match(res, "F\\(\\s*2,\\s*71\\)\\s*=\\s*316\\.54")
  expect_manual_output_match(res, "R-squared\\s*=\\s*0\\.8992")
  expect_manual_row_approx(res, "^\\s*length\\s+", c(31.44455, 1.601234, 19.64, 0.000, 28.25178, 34.63732), tol = 1e-3)
  expect_manual_row_approx(res, "^\\s*Domestic\\s+", c(-2850.25, 315.9691, -9.02, 0.000, -3480.274, -2220.225), tol = 1e-1)
  expect_manual_row_approx(res, "^\\s*Foreign\\s+", c(-2983.927, 275.1041, -10.85, 0.000, -3532.469, -2435.385), tol = 1e-1)

  expect_manual_output_match(res, "F\\(\\s*3,\\s*71\\)\\s*=\\s*3802\\.03")
  expect_manual_output_match(res, "R-squared\\s*=\\s*0\\.9938")

  expect_manual_output_match(res, "option hascons false")
  expect_manual_output_match(res, "F\\(\\s*1,\\s*72\\)\\s*=\\s*613\\.27")
  expect_manual_row_approx(res, "^\\s*length\\s+", c(33.01988, 1.333364, 24.76, 0.000, 30.36187, 35.67789), tol = 1e-3)
  expect_manual_row_approx(res, "^\\s*_cons\\s+", c(-3186.047, 252.3113, -12.63, 0.000, -3689.02, -2683.073), tol = 1e-1)

  expect_manual_output_match(res, "omitted because of collinearity")
})

test_that("regress: examples 5-6 robust, HC2, and HC3 standard errors", {
  res <- run_manual_example(
    c(
      'use "auto.dta", clear',
      "generate gpmw = ((1/mpg)/weight)*100*1000",
      "summarize gpmw",
      "regress gpmw foreign",
      "regress gpmw foreign, vce(robust)",
      "tabulate foreign, summarize(gpmw)",
      "regress gpmw foreign, vce(hc2)",
      "regress gpmw foreign, vce(hc3)"
    )
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_row_approx(res, "^\\s*gpmw\\s+", c(74, 1.682184, 0.2426311, 1.09553, 2.30521), tol = 1e-5)
  expect_manual_output_match(res, "F\\(\\s*1,\\s*72\\)\\s*=\\s*20\\.07")
  expect_manual_output_match(res, "F\\(\\s*1,\\s*72\\)\\s*=\\s*13\\.13")
  expect_manual_row_approx(res, "^\\s*foreign\\s+", c(0.2461526, 0.0679238, 3.62, 0.001, 0.1107489, 0.3815563), tol = 1e-4)
  expect_manual_output_match(res, "F\\(\\s*1,\\s*72\\)\\s*=\\s*12\\.93")
  expect_manual_row_approx(res, "^\\s*foreign\\s+", c(0.2461526, 0.0684669, 3.60, 0.001, 0.1096662, 0.3826389), tol = 1e-4)
  expect_manual_output_match(res, "F\\(\\s*1,\\s*72\\)\\s*=\\s*12\\.38")
  expect_manual_row_approx(res, "^\\s*foreign\\s+", c(0.2461526, 0.069969, 3.52, 0.001, 0.1066719, 0.3856332), tol = 1e-4)
})

test_that("regress: example 7 clustering, xtreg, hausman, and multiway clustering", {
  res <- run_manual_example(
    c(
      'use "regsmpl.dta", clear',
      "regress ln_wage age c.age#c.age tenure",
      "regress ln_wage age c.age#c.age tenure, vce(cluster id)",
      "xtreg ln_wage age c.age#c.age tenure, re",
      "estimates store random",
      "xtreg ln_wage age c.age#c.age tenure, fe",
      "hausman . random",
      "regress ln_wage age c.age#c.age tenure, vce(cluster idcode grade) clustertable"
    ),
    data = c("regsmpl")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "Number\\s+of\\s+obs\\s*=\\s*28,101")
  expect_manual_output_match(res, "F\\(\\s*3,\\s*28097\\)\\s*=\\s*1842\\.45")
  expect_manual_row_approx(res, "^\\s*tenure\\s+", c(0.0390877, 0.0007743, 50.48, 0.000, 0.0375699, 0.0406054), tol = 1e-5)
  expect_manual_output_match(res, "F\\(\\s*3,\\s*4698\\)\\s*=\\s*748\\.82")
  expect_manual_row_approx(res, "^\\s*tenure\\s+", c(0.0390877, 0.0014425, 27.10, 0.000, 0.0362596, 0.0419157), tol = 1e-5)
  expect_manual_row_approx(res, "^\\s*tenure\\s+", c(0.0260135, 0.0007477, 34.79, 0.000, 0.0245481, 0.0274789), tol = 1e-4)
  expect_manual_row_approx(res, "^\\s*tenure\\s+", c(0.021738, 0.000799, 27.21, 0.000, 0.020172, 0.023304), tol = 1e-4)
  expect_manual_output_match(res, "chi2\\(3\\)")
  expect_manual_row_approx(res, "^\\s*=\\s*", c(336.62), tol = 0.5)
  expect_manual_output_match(res, "F\\(\\s*3,\\s*18\\)\\s*=\\s*247\\.23")
  expect_manual_row_approx(res, "^\\s*tenure\\s+", c(0.0391104, 0.0018302, 21.37, 0.000, 0.0352653, 0.0429554), tol = 1e-4)
})

test_that("regress: example 8 analytic weights and testparm", {
  res <- run_manual_example(
    c(
      'use "census9.dta", clear',
      "describe",
      "regress drate medage i.region [aweight=pop]",
      "testparm i.region"
    ),
    data = c("census9")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "sum of wgt is 225,907,472")
  expect_manual_output_match(res, "F\\(\\s*4,\\s*45\\)\\s*=\\s*37\\.21")
  expect_manual_output_match(res, "R-squared\\s*=\\s*0\\.7679")
  expect_manual_row_approx(res, "^\\s*medage\\s+", c(4.283183, 0.5393329, 7.94, 0.000, 3.196911, 5.369455), tol = 1e-4)
  expect_manual_row_approx(res, "^\\s*West\\s+", c(-10.90629, 2.681349, -4.07, 0.000, -16.30681, -5.505777), tol = 1e-3)
  expect_manual_row_approx(res, "^\\s*_cons\\s+", c(-39.14727, 17.23613, -2.27, 0.028, -73.86262, -4.431915), tol = 1e-2)
  expect_manual_output_match(res, "F\\(\\s*3,\\s*45\\)\\s*=\\s*9\\.84")
  expect_manual_output_match(res, "Prob\\s+>\\s+F\\s*=\\s*0\\.0000")
})
