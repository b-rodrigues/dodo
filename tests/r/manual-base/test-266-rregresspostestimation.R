# Stata 19 Base Reference Manual — regress postestimation
# https://www.stata.com/manuals/rregresspostestimation.pdf
#
# Covers Stata 19 [R] regress postestimation Examples 1–13:
#   Ex 1–3:  predict xb (auto + newautos out-of-sample), predict stdf
#   Ex 4:    predict xdist, hat; summarize xdist, detail; list
#   Ex 5:    predict rstandard and rstudent on price weight foreign##c.mpg
#   Ex 6:    predict resid, dfits, cooksd, welsch
#   Ex 7:    predict covratio
#   Ex 8:    predict dfbeta(1.foreign) and dfbeta(mpg)
#   Ex 9:    dfbeta and dfbeta mpg weight
#   Ex 10:   estat ovtest, estat hettest, estat hettest rhs mtest(bonf),
#            estat szroeter rhs mtest(holm), estat imtest
#   Ex 11:   estat vif on auto.dta
#   Ex 12:   estat vif on bodyfat.dta (full + correlate + reduced)
#   Ex 13:   estat vif and estat vif, uncentered on extreme_collin.dta

test_that("regresspostestimation: examples 1-3 fitted values and out-of-sample predict", {
  res <- run_manual_example(
    c(
      'use "auto.dta", clear',
      "regress mpg weight foreign",
      "predict pmpg",
      "summarize pmpg mpg",
      'use "newautos.dta", clear',
      "predict pmpg",
      "predict se_pmpg, stdf",
      "list, divider"
    ),
    data = c("newautos")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "Model\\s+1619\\.2877\\s+2\\s+809\\.643849\\s+Prob\\s+>\\s+F\\s+=\\s+0\\.0000")
  expect_manual_output_match(res, "\\(option xb assumed; fitted values\\)")
  expect_manual_row_approx(res, "^\\s*pmpg\\s+", c(74, 21.2973, 4.709779, 9.794333, 29.82151), tol = 1e-4)
  expect_manual_row_approx(res, "^\\s*mpg\\s+", c(74, 21.2973, 5.785503, 12, 41), tol = 1e-4)

  # Examples 2-3: out-of-sample xb and stdf on newautos.dta
  expect_manual_row_approx(
    res,
    "^\\s*\\d+\\.\\s+Pont\\.\\s+Sunbird\\s+",
    c(2690, 23.95829, 3.462791),
    tol = 1e-4,
    label = "newautos Pont. Sunbird"
  )
  expect_manual_row_approx(
    res,
    "^\\s*\\d+\\.\\s+Volvo\\s+260\\s+",
    c(3170, 19.14607, 3.525875),
    tol = 1e-4,
    label = "newautos Volvo 260"
  )
  expect_manual_output_match(res, "Pont\\.\\s+Sunbird\\s+2690\\s+Domestic")
  expect_manual_output_match(res, "Volvo\\s+260\\s+3170\\s+Foreign")
})

test_that("regresspostestimation: example 4 leverage (hat) and detail summary", {
  res <- run_manual_example(
    c(
      'use "auto.dta", clear',
      "regress mpg weight foreign",
      "predict xdist, hat",
      "summarize xdist, detail",
      "list foreign make mpg if xdist>.08, divider"
    )
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "Leverage")
  expect_manual_row_approx(res, "^\\s*1%\\s+", c(0.0192325, 0.0192325), tol = 1e-6, label = "p1")
  expect_manual_row_approx(res, "^\\s*5%\\s+", c(0.0192686, 0.0192366), tol = 1e-6, label = "p5")
  expect_manual_row_approx(res, "^\\s*10%\\s+", c(0.0193448, 0.019241), tol = 1e-6, label = "p10")
  expect_manual_row_approx(res, "^\\s*25%\\s+", c(0.0220291, 0.0192686), tol = 1e-6, label = "p25")
  expect_manual_row_approx(res, "^\\s*50%\\s+", c(0.0383797), tol = 1e-6, label = "p50")
  expect_manual_row_approx(res, "^\\s*75%\\s+", c(0.0494002, 0.0880814), tol = 1e-6, label = "p75")
  expect_manual_row_approx(res, "^\\s*90%\\s+", c(0.0693432, 0.099715), tol = 1e-6, label = "p90")
  expect_manual_row_approx(res, "^\\s*95%\\s+", c(0.0880814, 0.099715), tol = 1e-6, label = "p95")
  expect_manual_row_approx(res, "^\\s*99%\\s+", c(0.1003283, 0.1003283), tol = 1e-6, label = "p99")
  expect_manual_output_match(res, "Obs\\s+74")
  expect_manual_output_match(res, "Sum of wgt\\.\\s+74")
  expect_manual_row_approx(res, ".*Mean\\s+", c(0.0405405), tol = 1e-6, label = "hat mean")
  expect_manual_row_approx(res, ".*Std\\.\\s*dev\\.\\s+", c(0.0207624), tol = 1e-6, label = "hat sd")
  expect_manual_row_approx(res, ".*Variance\\s+", c(0.0004311), tol = 1e-6, label = "hat var")
  expect_manual_row_approx(res, ".*Skewness\\s+", c(1.159745), tol = 1e-5, label = "hat skew")
  expect_manual_row_approx(res, ".*Kurtosis\\s+", c(4.083313), tol = 1e-5, label = "hat kurt")

  expect_manual_output_match(res, "Domestic\\s+Ford Fiesta\\s+28")
  expect_manual_output_match(res, "Domestic\\s+Linc\\. Continental\\s+12")
  expect_manual_output_match(res, "Domestic\\s+Linc\\. Mark V\\s+12")
  expect_manual_output_match(res, "Domestic\\s+Plym\\. Champ\\s+34")
  expect_manual_output_match(res, "Foreign\\s+Peugeot 604\\s+14")
})

test_that("regresspostestimation: example 5 standardized residuals (rstandard)", {
  res <- run_manual_example(
    c(
      'use "auto.dta", clear',
      "regress price weight foreign##c.mpg",
      "predict esta if e(sample), rstandard",
      'list make price esta if make=="VW Diesel"'
    )
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_row_approx(
    res,
    "^\\s*\\d+\\.\\s+VW\\s+Diesel\\s+",
    c(5397, 0.6142691),
    tol = 1e-5,
    label = "VW Diesel esta"
  )
})

test_that("regresspostestimation: example 5 Studentized residuals (rstudent)", {
  res <- run_manual_example(
    c(
      'use "auto.dta", clear',
      "regress price weight foreign##c.mpg",
      "predict esta if e(sample), rstandard",
      "predict estu if e(sample), rstudent",
      'list make price esta estu if make=="VW Diesel"'
    )
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_row_approx(
    res,
    "^\\s*\\d+\\.\\s+VW\\s+Diesel\\s+",
    c(5397, 0.6142691, 0.6114758),
    tol = 1e-5,
    label = "VW Diesel esta estu"
  )
})

test_that("regresspostestimation: example 6 resid, dfits, cooksd, and welsch", {
  res <- run_manual_example(
    c(
      'use "auto.dta", clear',
      "regress price weight foreign##c.mpg",
      "predict e if e(sample), resid",
      "predict dfits, dfits",
      "list make price e dfits if abs(dfits) > 2*sqrt(5/74), divider",
      "predict cooksd if e(sample), cooksd",
      "list make price e cooksd if cooksd > 4/74, divider",
      "predict wd, welsch",
      "list make price e wd if abs(wd) > 3*sqrt(5), divider"
    )
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)

  # DFITS
  expect_manual_row_approx(res, "^\\s*\\d+\\.\\s+Cad\\.\\s+Eldorado\\s+", c(14500, 7271.96, 0.9564455), tol = 1e-3, label = "dfits Eldorado")
  expect_manual_row_approx(res, "^\\s*\\d+\\.\\s+Cad\\.\\s+Seville\\s+", c(15906, 5036.348, 1.356619), tol = 1e-3, label = "dfits Seville")
  expect_manual_row_approx(res, "^\\s*\\d+\\.\\s+Ford\\s+Fiesta\\s+", c(4389, 3164.872, 0.5724172), tol = 1e-3, label = "dfits Fiesta")
  expect_manual_row_approx(res, "^\\s*\\d+\\.\\s+Linc\\.\\s+Mark V\\s+", c(13594, 3109.193, 0.5200413), tol = 1e-3, label = "dfits Mark V")
  expect_manual_row_approx(res, "^\\s*\\d+\\.\\s+Linc\\.\\s+Versailles\\s+", c(13466, 6560.912, 0.8760136), tol = 1e-3, label = "dfits Versailles")
  expect_manual_row_approx(res, "^\\s*\\d+\\.\\s+Plym\\.\\s+Arrow\\s+", c(4647, -3312.968, -0.9384231), tol = 1e-3, label = "dfits Arrow")

  # Cook's distance
  expect_manual_row_approx(res, "^\\s*\\d+\\.\\s+Cad\\.\\s+Eldorado\\s+", c(14500, 7271.96, 0.1492676), tol = 1e-3, label = "cooksd Eldorado")
  expect_manual_row_approx(res, "^\\s*\\d+\\.\\s+Cad\\.\\s+Seville\\s+", c(15906, 5036.348, 0.3328515), tol = 1e-3, label = "cooksd Seville")
  expect_manual_row_approx(res, "^\\s*\\d+\\.\\s+Ford\\s+Fiesta\\s+", c(4389, 3164.872, 0.0638815), tol = 1e-3, label = "cooksd Fiesta")
  expect_manual_row_approx(res, "^\\s*\\d+\\.\\s+Linc\\.\\s+Versailles\\s+", c(13466, 6560.912, 0.1308004), tol = 1e-3, label = "cooksd Versailles")
  expect_manual_row_approx(res, "^\\s*\\d+\\.\\s+Plym\\.\\s+Arrow\\s+", c(4647, -3312.968, 0.1700736), tol = 1e-3, label = "cooksd Arrow")

  # Welsch distance
  expect_manual_row_approx(res, "^\\s*\\d+\\.\\s+Cad\\.\\s+Eldorado\\s+", c(14500, 7271.96, 8.394372), tol = 1e-3, label = "welsch Eldorado")
  expect_manual_row_approx(res, "^\\s*\\d+\\.\\s+Cad\\.\\s+Seville\\s+", c(15906, 5036.348, 12.81125), tol = 1e-3, label = "welsch Seville")
  expect_manual_row_approx(res, "^\\s*\\d+\\.\\s+Linc\\.\\s+Versailles\\s+", c(13466, 6560.912, 7.703005), tol = 1e-3, label = "welsch Versailles")
  expect_manual_row_approx(res, "^\\s*\\d+\\.\\s+Plym\\.\\s+Arrow\\s+", c(4647, -3312.968, -8.981481), tol = 1e-3, label = "welsch Arrow")
})

test_that("regresspostestimation: example 7 covratio", {
  res <- run_manual_example(
    c(
      'use "auto.dta", clear',
      "regress price weight foreign##c.mpg",
      "predict e if e(sample), resid",
      "predict covr, covratio",
      "list make price e covr if abs(covr-1) >= 3*5/74, divider"
    )
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_row_approx(res, "^\\s*\\d+\\.\\s+Cad\\.\\s+Eldorado\\s+", c(14500, 7271.96, 0.3814242), tol = 1e-3, label = "covr Eldorado")
  expect_manual_row_approx(res, "^\\s*\\d+\\.\\s+Cad\\.\\s+Seville\\s+", c(15906, 5036.348, 0.7386969), tol = 1e-3, label = "covr Seville")
  expect_manual_row_approx(res, "^\\s*\\d+\\.\\s+Linc\\.\\s+Versailles\\s+", c(13466, 6560.912, 0.4761695), tol = 1e-3, label = "covr Versailles")
  expect_manual_row_approx(res, "^\\s*\\d+\\.\\s+Plym\\.\\s+Champ\\s+", c(4425, 1621.747, 1.27782), tol = 1e-3, label = "covr Champ")
  expect_manual_row_approx(res, "^\\s*\\d+\\.\\s+Audi\\s+5000\\s+", c(9690, 591.2883, 1.206842), tol = 1e-3, label = "covr Audi")
  expect_manual_row_approx(res, "^\\s*\\d+\\.\\s+Datsun\\s+210\\s+", c(4589, 19.81829, 1.284801), tol = 1e-3, label = "covr Datsun")
  expect_manual_row_approx(res, "^\\s*\\d+\\.\\s+Peugeot\\s+604\\s+", c(12990, 1037.184, 1.348219), tol = 1e-3, label = "covr Peugeot")
  expect_manual_row_approx(res, "^\\s*\\d+\\.\\s+Subaru\\s+", c(3798, -909.5894, 1.264677), tol = 1e-3, label = "covr Subaru")
  expect_manual_row_approx(res, "^\\s*\\d+\\.\\s+VW\\s+Diesel\\s+", c(5397, 999.7209, 1.630653), tol = 1e-3, label = "covr VW Diesel")
  expect_manual_row_approx(res, "^\\s*\\d+\\.\\s+Volvo\\s+260\\s+", c(11995, 1327.668, 1.211888), tol = 1e-3, label = "covr Volvo")
})

test_that("regresspostestimation: example 8 predict dfbeta() option", {
  res <- run_manual_example(
    c(
      'use "auto.dta", clear',
      "regress price weight foreign##c.mpg",
      "sort foreign make",
      "predict dfor, dfbeta(1.foreign)",
      "list make price foreign dfor if abs(dfor) > 2/sqrt(74), divider",
      "predict dmpg, dfbeta(mpg)",
      "list make price mpg dmpg if abs(dmpg) > 2/sqrt(74), divider"
    )
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)

  # dfbeta(1.foreign)
  expect_manual_row_approx(res, "^\\s*\\d+\\.\\s+Cad\\.\\s+Eldorado\\s+", c(14500, -0.5290519), tol = 1e-4, label = "dfor Eldorado")
  expect_manual_row_approx(res, "^\\s*\\d+\\.\\s+Cad\\.\\s+Seville\\s+", c(15906, 0.8243419), tol = 1e-4, label = "dfor Seville")
  expect_manual_row_approx(res, "^\\s*\\d+\\.\\s+Linc\\.\\s+Versailles\\s+", c(13466, -0.5283729), tol = 1e-4, label = "dfor Versailles")
  expect_manual_row_approx(res, "^\\s*\\d+\\.\\s+Plym\\.\\s+Arrow\\s+", c(4647, -0.6622424), tol = 1e-4, label = "dfor Arrow")
  expect_manual_row_approx(res, "^\\s*\\d+\\.\\s+Plym\\.\\s+Champ\\s+", c(4425, 0.2371104), tol = 1e-4, label = "dfor Champ")
  expect_manual_row_approx(res, "^\\s*\\d+\\.\\s+Peugeot\\s+604\\s+", c(12990, 0.2552032), tol = 1e-4, label = "dfor Peugeot")
  expect_manual_row_approx(res, "^\\s*\\d+\\.\\s+Toyota\\s+Corona\\s+", c(5719, -0.256431), tol = 1e-4, label = "dfor Corona")

  # dfbeta(mpg)
  expect_manual_row_approx(res, "^\\s*\\d+\\.\\s+Cad\\.\\s+Eldorado\\s+", c(14500, 14, -0.5970351), tol = 1e-4, label = "dmpg Eldorado")
  expect_manual_row_approx(res, "^\\s*\\d+\\.\\s+Cad\\.\\s+Seville\\s+", c(15906, 21, 1.134269), tol = 1e-4, label = "dmpg Seville")
  expect_manual_row_approx(res, "^\\s*\\d+\\.\\s+Linc\\.\\s+Versailles\\s+", c(13466, 14, -0.6069287), tol = 1e-4, label = "dmpg Versailles")
  expect_manual_row_approx(res, "^\\s*\\d+\\.\\s+Plym\\.\\s+Arrow\\s+", c(4647, 28, -0.8925859), tol = 1e-4, label = "dmpg Arrow")
  expect_manual_row_approx(res, "^\\s*\\d+\\.\\s+Plym\\.\\s+Champ\\s+", c(4425, 34, 0.3186909), tol = 1e-4, label = "dmpg Champ")
})

test_that("regresspostestimation: example 9 dfbeta command", {
  res <- run_manual_example(
    c(
      'use "auto.dta", clear',
      "regress price weight foreign##c.mpg",
      "dfbeta",
      "dfbeta mpg weight"
    )
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "_dfbeta_1:\\s+DFBETA weight")
  expect_manual_output_match(res, "_dfbeta_2:\\s+DFBETA 1\\.foreign")
  expect_manual_output_match(res, "_dfbeta_3:\\s+DFBETA mpg")
  expect_manual_output_match(res, "_dfbeta_4:\\s+DFBETA 1\\.foreign#c\\.mpg")
  expect_manual_output_match(res, "_dfbeta_5:\\s+DFBETA weight")
  expect_manual_output_match(res, "_dfbeta_6:\\s+DFBETA mpg")
})

test_that("regresspostestimation: example 10 estat ovtest", {
  res <- run_manual_example(
    c(
      'use "auto.dta", clear',
      "regress price weight foreign##c.mpg",
      "estat ovtest"
    )
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "Ramsey RESET test for omitted variables")
  expect_manual_output_match(res, "Omitted:\\s+Powers of fitted values of price")
  expect_manual_output_match(res, "H0:\\s+Model has no omitted variables")
  expect_manual_output_match(res, "F\\(3,\\s*66\\)\\s*=\\s*7\\.77")
  expect_manual_output_match(res, "Prob\\s+>\\s+F\\s*=\\s*0\\.0002")
})

test_that("regresspostestimation: example 10 estat hettest", {
  res <- run_manual_example(
    c(
      'use "auto.dta", clear',
      "regress price weight foreign##c.mpg",
      "estat hettest"
    )
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "Breusch-?\\s*Pagan/Cook-?\\s*Weisberg test for heteroskedasticity")
  expect_manual_output_match(res, "Assumption:\\s+Normal error terms")
  expect_manual_output_match(res, "Variable:\\s+Fitted values of price")
  expect_manual_output_match(res, "H0:\\s+Constant variance")
  expect_manual_output_match(res, "chi2\\(1\\)\\s*=\\s*6\\.50")
  expect_manual_output_match(res, "Prob\\s+>\\s+chi2\\s*=\\s*0\\.0108")
})

test_that("regresspostestimation: example 10 estat hettest rhs mtest(bonf)", {
  res <- run_manual_example(
    c(
      'use "auto.dta", clear',
      "regress price weight foreign##c.mpg",
      "estat hettest, rhs mtest(bonf)"
    )
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "Breusch-?\\s*Pagan/Cook-?\\s*Weisberg test for heteroskedasticity")
  expect_manual_output_match(res, "Assumption:\\s+Normal error terms")
  expect_manual_output_match(res, "H0:\\s+Constant variance")
  expect_manual_row_approx(res, "^\\s*weight\\s+", c(15.24, 1, 0.0004), tol = 1e-2, label = "hettest weight")
  expect_manual_row_approx(res, "^\\s*Foreign\\s+", c(6.15, 1, 0.0525), tol = 1e-2, label = "hettest 1.foreign")
  expect_manual_row_approx(res, "^\\s*mpg\\s+", c(9.04, 1, 0.0106), tol = 1e-2, label = "hettest mpg")
  expect_manual_row_approx(res, "^\\s*Foreign\\s+", c(6.02, 1, 0.0566), tol = 1e-2, label = "hettest 1.foreign#c.mpg")
  expect_manual_row_approx(res, "^\\s*Simultaneous\\s+", c(15.60, 4, 0.0036), tol = 1e-2, label = "hettest simultaneous")
  expect_manual_output_match(res, "Bonferroni-adjusted p-values")
})

test_that("regresspostestimation: example 10 estat szroeter rhs mtest(holm)", {
  res <- run_manual_example(
    c(
      'use "auto.dta", clear',
      "regress price weight foreign##c.mpg",
      "estat szroeter, rhs mtest(holm)"
    )
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "Szroeter['’]s test for homoskedasticity")
  expect_manual_output_match(res, "H0:\\s+Variance constant")
  expect_manual_output_match(res, "Ha:\\s+Variance monotonic in variables")
  expect_manual_row_approx(res, "^\\s*weight\\s+", c(17.07, 1, 0.0001), tol = 1e-2, label = "szroeter weight")
  expect_manual_row_approx(res, "^\\s*Foreign\\s+", c(6.15, 1, 0.0260), tol = 1e-2, label = "szroeter 1.foreign")
  expect_manual_row_approx(res, "^\\s*mpg\\s+", c(11.45, 1, 0.0021), tol = 1e-2, label = "szroeter mpg")
  expect_manual_row_approx(res, "^\\s*Foreign\\s+", c(6.17, 1, 0.0260), tol = 1e-2, label = "szroeter 1.foreign#c.mpg")
  expect_manual_output_match(res, "Holm-adjusted p-values")
})

test_that("regresspostestimation: example 10 estat imtest", {
  res <- run_manual_example(
    c(
      'use "auto.dta", clear',
      "regress price weight foreign##c.mpg",
      "estat imtest"
    )
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "Cameron & Trivedi['’]s decomposition of IM-test")
  expect_manual_row_approx(res, "^\\s*Heteroskedasticity\\s+", c(18.86, 10, 0.0420), tol = 1e-2, label = "imtest het")
  expect_manual_row_approx(res, "^\\s*Skewness\\s+", c(11.69, 4, 0.0198), tol = 1e-2, label = "imtest skew")
  expect_manual_row_approx(res, "^\\s*Kurtosis\\s+", c(2.33, 1, 0.1273), tol = 1e-2, label = "imtest kurt")
  expect_manual_row_approx(res, "^\\s*Total\\s+", c(32.87, 15, 0.0049), tol = 1e-2, label = "imtest total")
})

test_that("regresspostestimation: example 11 estat vif on auto", {
  res <- run_manual_example(
    c(
      'use "auto.dta", clear',
      "regress price mpg rep78 trunk headroom length turn displ gear_ratio",
      "estat vif"
    )
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "F\\(\\s*8,\\s*60\\)\\s*=\\s*6\\.33")
  expect_manual_output_match(res, "R-squared\\s*=\\s*0\\.4579")
  expect_manual_row_approx(res, "^\\s*length\\s+", c(8.22, 0.121614), tol = 1e-2, label = "vif length")
  expect_manual_row_approx(res, "^\\s*displacement\\s+", c(6.50, 0.153860), tol = 1e-2, label = "vif displacement")
  expect_manual_row_approx(res, "^\\s*turn\\s+", c(4.85, 0.205997), tol = 1e-2, label = "vif turn")
  expect_manual_row_approx(res, "^\\s*gear_ratio\\s+", c(3.45, 0.290068), tol = 1e-2, label = "vif gear_ratio")
  expect_manual_row_approx(res, "^\\s*mpg\\s+", c(3.03, 0.330171), tol = 1e-2, label = "vif mpg")
  expect_manual_row_approx(res, "^\\s*trunk\\s+", c(2.88, 0.347444), tol = 1e-2, label = "vif trunk")
  expect_manual_row_approx(res, "^\\s*headroom\\s+", c(1.80, 0.554917), tol = 1e-2, label = "vif headroom")
  expect_manual_row_approx(res, "^\\s*rep78\\s+", c(1.46, 0.686147), tol = 1e-2, label = "vif rep78")
  expect_manual_row_approx(res, "^\\s*Mean VIF\\s+", c(4.02), tol = 1e-2, label = "vif mean")
})

test_that("regresspostestimation: example 12 estat vif on bodyfat", {
  res <- run_manual_example(
    c(
      'use "bodyfat.dta", clear',
      "regress bodyfat tricep thigh midarm",
      "estat vif",
      "correlate triceps thigh midarm",
      "regress bodyfat thigh midarm",
      "estat vif"
    ),
    data = c("bodyfat")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "F\\(\\s*3,\\s*16\\)\\s*=\\s*21\\.52")
  expect_manual_output_match(res, "R-squared\\s*=\\s*0\\.8014")
  expect_manual_row_approx(res, "^\\s*triceps\\s+", c(708.84, 0.001411), tol = 1e-1, label = "bodyfat vif triceps")
  expect_manual_row_approx(res, "^\\s*thigh\\s+", c(564.34, 0.001772), tol = 1e-1, label = "bodyfat vif thigh")
  expect_manual_row_approx(res, "^\\s*midarm\\s+", c(104.61, 0.009560), tol = 1e-1, label = "bodyfat vif midarm")
  expect_manual_row_approx(res, "^\\s*Mean VIF\\s+", c(459.26), tol = 1e-1, label = "bodyfat mean vif")

  expect_manual_row_approx(res, "^\\s*thigh\\s+", c(0.9238, 1.0000), tol = 1e-4, label = "correlate thigh")
  expect_manual_row_approx(res, "^\\s*midarm\\s+", c(0.4578, 0.0847, 1.0000), tol = 1e-4, label = "correlate midarm")

  expect_manual_output_match(res, "F\\(\\s*2,\\s*17\\)\\s*=\\s*29\\.40")
  expect_manual_output_match(res, "R-squared\\s*=\\s*0\\.7757")
  expect_manual_row_approx(res, "^\\s*midarm\\s+", c(1.01, 0.992831), tol = 1e-2, label = "bodyfat reduced vif midarm")
  expect_manual_row_approx(res, "^\\s*thigh\\s+", c(1.01, 0.992831), tol = 1e-2, label = "bodyfat reduced vif thigh")
  expect_manual_row_approx(res, "^\\s*Mean VIF\\s+", c(1.01), tol = 1e-2, label = "bodyfat reduced mean vif")
})

test_that("regresspostestimation: example 13 estat vif and uncentered on extreme_collin", {
  res <- run_manual_example(
    c(
      'use "extreme_collin.dta", clear',
      "regress y one x z",
      "estat vif",
      "estat vif, uncentered"
    ),
    data = c("extreme_collin")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "F\\(\\s*3,\\s*96\\)\\s*=\\s*2710\\.27")
  expect_manual_output_match(res, "R-squared\\s*=\\s*0\\.9883")

  # Centered VIF
  expect_manual_row_approx(res, "^\\s*z\\s+", c(1.03, 0.968488), tol = 1e-2, label = "centered vif z")
  expect_manual_row_approx(res, "^\\s*x\\s+", c(1.03, 0.971307), tol = 1e-2, label = "centered vif x")
  expect_manual_row_approx(res, "^\\s*one\\s+", c(1.00, 0.995425), tol = 1e-2, label = "centered vif one")
  expect_manual_row_approx(res, "^\\s*Mean VIF\\s+", c(1.02), tol = 1e-2, label = "centered mean vif")

  # Uncentered VIF
  expect_manual_row_approx(res, "^\\s*one\\s+", c(402.94, 0.002482), tol = 1e-1, label = "uncentered vif one")
  expect_manual_row_approx(res, "^\\s*_cons\\s+", c(401.26, 0.002492), tol = 1e-1, label = "uncentered vif _cons")
  expect_manual_row_approx(res, "^\\s*z\\s+", c(2.93, 0.341609), tol = 1e-2, label = "uncentered vif z")
  expect_manual_row_approx(res, "^\\s*x\\s+", c(1.13, 0.888705), tol = 1e-2, label = "uncentered vif x")
  expect_manual_row_approx(res, "^\\s*Mean VIF\\s+", c(202.06), tol = 1e-1, label = "uncentered mean vif")
})
