# Stata 19 Base Reference Manual — margins
# https://www.stata.com/manuals/rmargins.pdf
#
# Core examples covered:
#   Example 1:  regress y i.sex i.group; margins sex (+ r() stored results)
#   Example 2:  logistic outcome i.sex i.group; margins sex (+ r() stored results)
#   Example 3:  margins sex, atmeans
#   Example 4:  margins sex group (after logistic outcome i.sex i.group)
#   Example 5:  logistic outcome i.sex i.group sex#group; margins sex group
#   Example 6:  logistic outcome i.sex i.group sex#group age; margins sex group
#   Example 7:  margins age (expects r(322)); margins; margins, at(age=40); margins, at(age=(30(5)50))
#   Example 8:  margins sex#group
#   Example 9:  margins if sex==0, at(sex=(0 1)); margins if sex==1, at(sex=(0 1))
#   Example 10: margins, over(sex) at(sex=(0 1)) post (+ e() stored results);
#               margins, coeflegend; test _b[2._at#1.sex] = _b[1._at#1.sex];
#               margins, over(sex) at(sex=(0 1)) contrast(atcontrast(r._at) wald)
#   Example 11: tobit ycn i.sex i.group sex#group age, ul(90); margins sex, predict(ystar(.,90))
#   Example 12: margins sex, expression(predict(ystar(.,90))/predict(xb));
#               margins, over(sex) expression(predict(ystar(0,90))/predict(xb));
#               margins, expression(3000*(predict(xb)-predict(ystar(.,90))))
#   Example 16: logistic outcome treatment##group age c.age#c.age treatment#c.age; margins, dydx(treatment)
#   Example 17: margins, dydx(*)
#   Example 18: margins group, dydx(treatment) at(age=(20(10)60))

tol_marg_ols <- c(1e-6, 1e-6, 1e-2, 1e-3, 1e-5, 1e-5)
tol_marg_mle <- c(1e-6, 1e-6, 1e-2, 1e-3, 1e-6, 1e-6)
tol_contrast_wald <- c(1e-2, 1e-4)
tol_contrast_est <- c(1e-6, 1e-6, 1e-6, 1e-6)

test_that("margins: Example 1 predictive margins after regress", {
  res <- run_manual_example(
    c(
      'use "margex.dta", clear',
      "regress y i.sex i.group",
      "margins sex"
    ),
    data = "margex"
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "Predictive margins\\s+Number of obs = 3,000")
  expect_manual_output_match(res, "Model VCE: OLS")
  expect_manual_output_match(res, "Expression: Linear prediction, predict\\(\\)")
  expect_manual_row_approx(
    res, "^\\s*Male\\s+",
    c(60.56034, 0.5781782, 104.74, 0.000, 59.42668, 61.69401),
    tol = tol_marg_ols, label = "Ex 1 Male"
  )
  expect_manual_row_approx(
    res, "^\\s*Female\\s+",
    c(78.88236, 0.5772578, 136.65, 0.000, 77.7505, 80.01422),
    tol = tol_marg_ols, label = "Ex 1 Female"
  )
})

test_that("margins: Example 1 stored r() results and r(table) after regress", {
  res <- run_manual_example(
    c(
      'use "margex.dta", clear',
      "regress y i.sex i.group",
      "margins sex",
      'display "R_N=" r(N)',
      'display "R_K_MARGINS=" r(k_margins)',
      'display "R_K_PREDICT=" r(k_predict)',
      'display "R_K_BY=" r(k_by)',
      'display "R_K_AT=" r(k_at)',
      'display "R_LEVEL=" r(level)',
      'display "R_CMD=" r(cmd)',
      'display "R_EST_CMD=" r(est_cmd)',
      'display "R_MODEL_VCE=" r(model_vce)',
      'display "R_VCE=" r(vce)',
      'display "R_MARGINS=" r(margins)',
      'display "R_TITLE=" r(title)',
      "matrix B = r(b)",
      'display "R_B1=" B[1,1]',
      'display "R_B2=" B[1,2]',
      "matrix V = r(V)",
      'display "R_V11=" V[1,1]',
      'display "R_V22=" V[2,2]',
      "matrix T = r(table)",
      'display "R_T_B1=" T[1,1]',
      'display "R_T_SE1=" T[2,1]',
      'display "R_T_LL1=" T[5,1]',
      'display "R_T_UL1=" T[6,1]',
      'display "R_T_DF1=" T[7,1]',
      'display "R_T_CRIT1=" T[8,1]'
    ),
    data = "margex"
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)

  # Currently populated by Dodo
  expect_equal(manual_num(res, "R_N"), 3000)
  expect_equal(manual_num(res, "R_B1"), 60.560342, tolerance = 1e-5)
  expect_equal(manual_num(res, "R_B2"), 78.882362, tolerance = 1e-5)
  expect_equal(manual_num(res, "R_V11"), 0.5781782^2, tolerance = 1e-5)
  expect_equal(manual_num(res, "R_V22"), 0.5772578^2, tolerance = 1e-5)
  expect_equal(manual_num(res, "R_T_B1"), 60.560342, tolerance = 1e-5)
  expect_equal(manual_num(res, "R_T_SE1"), 0.5781782, tolerance = 1e-5)

  # Stata 19 [R] margins Stored results
  expect_equal(manual_num(res, "R_K_MARGINS"), 1)
  expect_equal(manual_num(res, "R_K_PREDICT"), 1)
  expect_equal(manual_num(res, "R_K_BY"), 1)
  expect_equal(manual_num(res, "R_K_AT"), 0)
  expect_equal(manual_num(res, "R_LEVEL"), 95)
  expect_identical(manual_tag(res, "R_CMD"), "margins")
  expect_identical(manual_tag(res, "R_EST_CMD"), "regress")
  expect_identical(tolower(manual_tag(res, "R_MODEL_VCE")), "ols")
  expect_identical(tolower(manual_tag(res, "R_VCE")), "delta")
  expect_identical(manual_tag(res, "R_MARGINS"), "sex")
  expect_identical(manual_tag(res, "R_TITLE"), "Predictive margins")

  # r(table) after regress uses t(df_r=2996) critical value and matching CIs
  expect_equal(manual_num(res, "R_T_DF1"), 2996)
  expect_equal(manual_num(res, "R_T_CRIT1"), qt(0.975, df = 2996), tolerance = 1e-5)
  expect_true(abs(manual_num(res, "R_T_LL1") - 59.42668) < 1e-4,
              info = paste("R_T_LL1 =", manual_num(res, "R_T_LL1"), "vs expected 59.42668"))
  expect_true(abs(manual_num(res, "R_T_UL1") - 61.69401) < 1e-4,
              info = paste("R_T_UL1 =", manual_num(res, "R_T_UL1"), "vs expected 61.69401"))
})

test_that("margins: Example 2 predictive margins after logistic", {
  res <- run_manual_example(
    c(
      'use "margex.dta", clear',
      "logistic outcome i.sex i.group",
      "margins sex",
      'display "R_N=" r(N)',
      'display "R_EST_CMD=" r(est_cmd)',
      'display "R_MODEL_VCE=" r(model_vce)'
    ),
    data = "margex"
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "Predictive margins\\s+Number of obs = 3,000")
  expect_manual_output_match(res, "Model VCE: OIM")
  expect_manual_output_match(res, "Expression: Pr\\(outcome\\), predict\\(\\)")
  expect_manual_row_approx(
    res, "^\\s*Male\\s+",
    c(0.1286796, 0.0111424, 11.55, 0.000, 0.106841, 0.1505182),
    tol = tol_marg_mle, label = "Ex 2 Male"
  )
  expect_manual_row_approx(
    res, "^\\s*Female\\s+",
    c(0.1905087, 0.0089719, 21.23, 0.000, 0.1729241, 0.2080933),
    tol = tol_marg_mle, label = "Ex 2 Female"
  )
  expect_equal(manual_num(res, "R_N"), 3000)
  expect_identical(manual_tag(res, "R_EST_CMD"), "logistic")
  expect_identical(tolower(manual_tag(res, "R_MODEL_VCE")), "oim")
})

test_that("margins: Example 3 adjusted predictions with atmeans", {
  res <- run_manual_example(
    c(
      'use "margex.dta", clear',
      "logistic outcome i.sex i.group",
      "margins sex, atmeans",
      'display "R_N=" r(N)',
      'display "R_TITLE=" r(title)'
    ),
    data = "margex"
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "Adjusted predictions\\s+Number of obs = 3,000")
  expect_manual_output_match(res, "1\\.group = \\.3996667 \\(mean\\)")
  expect_manual_output_match(res, "2\\.group = \\.3726667 \\(mean\\)")
  expect_manual_output_match(res, "3\\.group = \\.2276667 \\(mean\\)")
  expect_manual_row_approx(
    res, "^\\s*Male\\s+",
    c(0.0966105, 0.0089561, 10.79, 0.000, 0.0790569, 0.1141641),
    tol = tol_marg_mle, label = "Ex 3 Male"
  )
  expect_manual_row_approx(
    res, "^\\s*Female\\s+",
    c(0.1508362, 0.0118064, 12.78, 0.000, 0.127696, 0.1739764),
    tol = tol_marg_mle, label = "Ex 3 Female"
  )
  expect_equal(manual_num(res, "R_N"), 3000)
  expect_identical(manual_tag(res, "R_TITLE"), "Adjusted predictions")
})

test_that("margins: Example 4 multiple margins from one command (sex group)", {
  res <- run_manual_example(
    c(
      'use "margex.dta", clear',
      "logistic outcome i.sex i.group",
      "margins sex group",
      'display "R_K_MARGINS=" r(k_margins)',
      'display "R_MARGINS=" r(margins)'
    ),
    data = "margex"
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "Predictive margins\\s+Number of obs = 3,000")
  expect_manual_row_approx(
    res, "^\\s*Male\\s+",
    c(0.1286796, 0.0111424, 11.55, 0.000, 0.106841, 0.1505182),
    tol = tol_marg_mle, label = "Ex 4 Male"
  )
  expect_manual_row_approx(
    res, "^\\s*Female\\s+",
    c(0.1905087, 0.0089719, 21.23, 0.000, 0.1729241, 0.2080933),
    tol = tol_marg_mle, label = "Ex 4 Female"
  )
  expect_manual_row_approx(
    res, "^\\s*1\\s+",
    c(0.2826207, 0.0146234, 19.33, 0.000, 0.2539593, 0.311282),
    tol = tol_marg_mle, label = "Ex 4 group 1"
  )
  expect_manual_row_approx(
    res, "^\\s*2\\s+",
    c(0.1074814, 0.0094901, 11.33, 0.000, 0.0888812, 0.1260817),
    tol = tol_marg_mle, label = "Ex 4 group 2"
  )
  expect_manual_row_approx(
    res, "^\\s*3\\s+",
    c(0.0291065, 0.0073417, 3.96, 0.000, 0.0147169, 0.043496),
    tol = tol_marg_mle, label = "Ex 4 group 3"
  )
  expect_equal(manual_num(res, "R_K_MARGINS"), 2)
  expect_identical(manual_tag(res, "R_MARGINS"), "sex group")
})

test_that("margins: Example 5 margins with interaction terms (sex group)", {
  res <- run_manual_example(
    c(
      'use "margex.dta", clear',
      "logistic outcome i.sex i.group sex#group",
      "margins sex group"
    ),
    data = "margex"
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_row_approx(
    res, "^\\s*Male\\s+",
    c(0.1561738, 0.0132774, 11.76, 0.000, 0.1301506, 0.182197),
    tol = tol_marg_mle, label = "Ex 5 Male"
  )
  expect_manual_row_approx(
    res, "^\\s*Female\\s+",
    c(0.1983749, 0.0101546, 19.54, 0.000, 0.1784723, 0.2182776),
    tol = tol_marg_mle, label = "Ex 5 Female"
  )
  expect_manual_row_approx(
    res, "^\\s*1\\s+",
    c(0.3211001, 0.0176403, 18.20, 0.000, 0.2865257, 0.3556744),
    tol = tol_marg_mle, label = "Ex 5 group 1"
  )
  expect_manual_row_approx(
    res, "^\\s*2\\s+",
    c(0.1152127, 0.0099854, 11.54, 0.000, 0.0956417, 0.1347838),
    tol = tol_marg_mle, label = "Ex 5 group 2"
  )
  expect_manual_row_approx(
    res, "^\\s*3\\s+",
    c(0.0265018, 0.0109802, 2.41, 0.016, 0.0049811, 0.0480226),
    tol = tol_marg_mle, label = "Ex 5 group 3"
  )
})

test_that("margins: Example 6 margins with continuous covariate age", {
  res <- run_manual_example(
    c(
      'use "margex.dta", clear',
      "logistic outcome i.sex i.group sex#group age",
      "margins sex group"
    ),
    data = "margex"
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_row_approx(
    res, "^\\s*Male\\s+",
    c(0.1600644, 0.0125653, 12.74, 0.000, 0.1354368, 0.184692),
    tol = tol_marg_mle, label = "Ex 6 Male"
  )
  expect_manual_row_approx(
    res, "^\\s*Female\\s+",
    c(0.1966902, 0.0100043, 19.66, 0.000, 0.1770821, 0.2162983),
    tol = tol_marg_mle, label = "Ex 6 Female"
  )
  expect_manual_row_approx(
    res, "^\\s*1\\s+",
    c(0.2251302, 0.0123233, 18.27, 0.000, 0.200977, 0.2492834),
    tol = tol_marg_mle, label = "Ex 6 group 1"
  )
  expect_manual_row_approx(
    res, "^\\s*2\\s+",
    c(0.150603, 0.0116505, 12.93, 0.000, 0.1277685, 0.1734376),
    tol = tol_marg_mle, label = "Ex 6 group 2"
  )
  expect_manual_row_approx(
    res, "^\\s*3\\s+",
    c(0.0736157, 0.0337256, 2.18, 0.029, 0.0075147, 0.1397167),
    tol = tol_marg_mle, label = "Ex 6 group 3"
  )
})

test_that("margins: Example 7a margins age errors with r(322) on continuous variable", {
  res <- run_manual_example(
    c(
      'use "margex.dta", clear',
      "logistic outcome i.sex i.group sex#group age",
      "capture noisily margins age",
      'display "EX7_RC=" _rc'
    ),
    data = "margex"
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_equal(manual_num(res, "EX7_RC"), 322)
  expect_manual_output_match(res, "factor age not found in list of covariates")
})

test_that("margins: Example 7b grand margin, at(age=40), and at(age=(30(5)50))", {
  res <- run_manual_example(
    c(
      'use "margex.dta", clear',
      "logistic outcome i.sex i.group sex#group age",
      "margins",
      'display "GRAND_N=" r(N)',
      "margins, at(age=40)",
      'display "AT40_K_AT=" r(k_at)',
      'display "AT40_ATSTATS1=" r(atstats1)',
      "matrix AT = r(at)",
      'display "AT40_MAT_AGE=" AT[1, colnumb(AT, "age")]',
      "margins, at(age=(30(5)50))",
      'display "ATLIST_K_AT=" r(k_at)',
      "matrix ATL = r(at)",
      'display "ATLIST_ROWS=" rowsof(ATL)'
    ),
    data = "margex"
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_row_approx(
    res, "^\\s*_cons\\s+",
    c(0.1696667, 0.0060941, 27.84, 0.000, 0.1577225, 0.1816109),
    tol = tol_marg_mle, label = "Ex 7 grand"
  )
  expect_manual_output_match(res, "At:\\s*age\\s*=\\s*40|1\\._at:\\s*age\\s*=\\s*40")
  expect_manual_row_approx(
    res, "^\\s*(?:_cons|age=40)\\s+",
    c(0.1133603, 0.0070731, 16.03, 0.000, 0.0994972, 0.1272234),
    tol = tol_marg_mle, label = "Ex 7 at(age=40)"
  )
  expect_manual_output_match(res, "1\\._at:\\s*age = 30")
  expect_manual_output_match(res, "2\\._at:\\s*age = 35")
  expect_manual_output_match(res, "3\\._at:\\s*age = 40")
  expect_manual_output_match(res, "4\\._at:\\s*age = 45")
  expect_manual_output_match(res, "5\\._at:\\s*age = 50")
  expect_manual_row_approx(res, "^\\s*1\\s+", c(0.0499999), tol = 1e-6, label = "Ex 7 age=30")
  expect_manual_row_approx(res, "^\\s*2\\s+", c(0.0760050), tol = 1e-6, label = "Ex 7 age=35")
  expect_manual_row_approx(res, "^\\s*3\\s+", c(0.1133603), tol = 1e-6, label = "Ex 7 age=40")
  expect_manual_row_approx(res, "^\\s*4\\s+", c(0.1647365), tol = 1e-6, label = "Ex 7 age=45")
  expect_manual_row_approx(res, "^\\s*5\\s+", c(0.2315390), tol = 1e-6, label = "Ex 7 age=50")

  expect_equal(manual_num(res, "AT40_K_AT"), 1)
  expect_match(manual_tag(res, "AT40_ATSTATS1"), "value")
  expect_equal(manual_num(res, "AT40_MAT_AGE"), 40)
  expect_equal(manual_num(res, "ATLIST_K_AT"), 1)
  expect_equal(manual_num(res, "ATLIST_ROWS"), 5)
})

test_that("margins: Example 8 margins of interaction sex#group", {
  res <- run_manual_example(
    c(
      'use "margex.dta", clear',
      "logistic outcome i.sex i.group sex#group age",
      "margins sex#group"
    ),
    data = "margex"
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "Predictive margins\\s+Number of obs = 3,000")
  expect_manual_row_approx(
    res, "^\\s*Male#1\\s+",
    c(0.2379605, 0.0237178, 10.03, 0.000, 0.1914745, 0.2844465),
    tol = tol_marg_mle, label = "Ex 8 Male#1"
  )
  expect_manual_row_approx(
    res, "^\\s*Male#2\\s+",
    c(0.0658294, 0.0105278, 6.25, 0.000, 0.0451953, 0.0864636),
    tol = tol_marg_mle, label = "Ex 8 Male#2"
  )
  expect_manual_row_approx(
    res, "^\\s*Male#3\\s+",
    c(0.0538001, 0.0136561, 3.94, 0.000, 0.0270347, 0.0805656),
    tol = tol_marg_mle, label = "Ex 8 Male#3"
  )
  expect_manual_row_approx(
    res, "^\\s*Female#1\\s+",
    c(0.2158632, 0.0112968, 19.11, 0.000, 0.1937218, 0.2380045),
    tol = tol_marg_mle, label = "Ex 8 Female#1"
  )
  expect_manual_row_approx(
    res, "^\\s*Female#2\\s+",
    c(0.2054406, 0.0183486, 11.20, 0.000, 0.1694781, 0.2414032),
    tol = tol_marg_mle, label = "Ex 8 Female#2"
  )
  expect_manual_row_approx(
    res, "^\\s*Female#3\\s+",
    c(0.085448, 0.0533914, 1.60, 0.110, -0.0191973, 0.1900932),
    tol = tol_marg_mle, label = "Ex 8 Female#3"
  )
})

test_that("margins: Example 9 decomposing margins with if sex==0 and if sex==1", {
  res_m <- run_manual_example(
    c(
      'use "margex.dta", clear',
      "logistic outcome i.sex i.group sex#group age",
      "margins if sex==0, at(sex=(0 1))",
      'display "EX9A_N=" r(N)',
      'display "EX9A_K_AT=" r(k_at)'
    ),
    data = "margex"
  )
  on.exit(unlink(res_m$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res_m$status, 0L, info = res_m$output)
  expect_manual_output_match(res_m, "Number of obs = 1,498")
  expect_manual_row_approx(
    res_m, "^\\s*1\\s+",
    c(0.0794393, 0.0062147, 12.78, 0.000, 0.0672586, 0.0916199),
    tol = tol_marg_mle, label = "Ex 9 if sex==0, _at=1"
  )
  expect_manual_row_approx(
    res_m, "^\\s*2\\s+",
    c(0.1335584, 0.0127351, 10.49, 0.000, 0.1085981, 0.1585187),
    tol = tol_marg_mle, label = "Ex 9 if sex==0, _at=2"
  )
  expect_equal(manual_num(res_m, "EX9A_N"), 1498)
  expect_equal(manual_num(res_m, "EX9A_K_AT"), 1)

  res_f <- run_manual_example(
    c(
      'use "margex.dta", clear',
      "logistic outcome i.sex i.group sex#group age",
      "margins if sex==1, at(sex=(0 1))",
      'display "EX9B_N=" r(N)',
      'display "EX9B_K_AT=" r(k_at)'
    ),
    data = "margex"
  )
  on.exit(unlink(res_f$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res_f$status, 0L, info = res_f$output)
  expect_manual_output_match(res_f, "Number of obs = 1,502")
  expect_manual_row_approx(
    res_f, "^\\s*1\\s+",
    c(0.2404749, 0.0199709, 12.04, 0.000, 0.2013326, 0.2796171),
    tol = tol_marg_mle, label = "Ex 9 if sex==1, _at=1"
  )
  expect_manual_row_approx(
    res_f, "^\\s*2\\s+",
    c(0.2596538, 0.0104756, 24.79, 0.000, 0.2391219, 0.2801857),
    tol = tol_marg_mle, label = "Ex 9 if sex==1, _at=2"
  )
  expect_equal(manual_num(res_f, "EX9B_N"), 1502)
  expect_equal(manual_num(res_f, "EX9B_K_AT"), 1)
})

test_that("margins: Example 10a over(sex) at(sex=(0 1)) post, e(), and test", {
  res <- run_manual_example(
    c(
      'use "margex.dta", clear',
      "logistic outcome i.sex i.group sex#group age",
      "margins, over(sex) at(sex=(0 1)) post",
      'display "E_CMD=" e(cmd)',
      'display "E_EST_CMD=" e(est_cmd)',
      'display "E_N=" e(N)',
      'display "E_K_BY=" e(k_by)',
      'display "E_K_AT=" e(k_at)',
      'display "E_OVER=" e(over)',
      'display "E_PROP=" e(properties)',
      "test _b[2._at#1.sex] = _b[1._at#1.sex]",
      'display "T_DF=" r(df)',
      'display "T_CHI2=" r(chi2)',
      'display "T_P=" r(p)'
    ),
    data = "margex"
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "Over:\\s+sex")
  expect_manual_row_approx(
    res, "^\\s*1#Male\\s+",
    c(0.0794393, 0.0062147, 12.78, 0.000, 0.0672586, 0.0916199),
    tol = tol_marg_mle, label = "Ex 10a 1#Male"
  )
  expect_manual_row_approx(
    res, "^\\s*1#Female\\s+",
    c(0.2404749, 0.0199709, 12.04, 0.000, 0.2013326, 0.2796171),
    tol = tol_marg_mle, label = "Ex 10a 1#Female"
  )
  expect_manual_row_approx(
    res, "^\\s*2#Male\\s+",
    c(0.1335584, 0.0127351, 10.49, 0.000, 0.1085981, 0.1585187),
    tol = tol_marg_mle, label = "Ex 10a 2#Male"
  )
  expect_manual_row_approx(
    res, "^\\s*2#Female\\s+",
    c(0.2596538, 0.0104756, 24.79, 0.000, 0.2391219, 0.2801857),
    tol = tol_marg_mle, label = "Ex 10a 2#Female"
  )
  expect_identical(manual_tag(res, "E_CMD"), "margins")
  expect_identical(manual_tag(res, "E_EST_CMD"), "logistic")
  expect_equal(manual_num(res, "E_N"), 3000)
  expect_equal(manual_num(res, "E_K_BY"), 2)
  expect_equal(manual_num(res, "E_K_AT"), 1)
  expect_identical(manual_tag(res, "E_OVER"), "sex")
  expect_identical(manual_tag(res, "E_PROP"), "b V")
  expect_equal(manual_num(res, "T_DF"), 1)
  expect_equal(manual_num(res, "T_CHI2"), 0.72, tolerance = 1e-2)
  expect_equal(manual_num(res, "T_P"), 0.3951, tolerance = 1e-3)
})

test_that("margins: Example 10b contrast(atcontrast(r._at) wald) with over(sex)", {
  res <- run_manual_example(
    c(
      'use "margex.dta", clear',
      "logistic outcome i.sex i.group sex#group age",
      "margins, over(sex) at(sex=(0 1)) contrast(atcontrast(r._at) wald)"
    ),
    data = "margex"
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "Contrasts of predictive margins\\s+Number of obs = 3,000")
  expect_manual_output_match(res, "Over:\\s+sex")
  expect_manual_row_approx(
    res, "^\\s*\\(2 vs 1\\) Male\\s+1\\s+",
    c(14.59, 0.0001),
    tol = tol_contrast_wald, label = "Ex 10b Male wald"
  )
  expect_manual_row_approx(
    res, "^\\s*\\(2 vs 1\\) Female\\s+1\\s+",
    c(0.72, 0.3951),
    tol = tol_contrast_wald, label = "Ex 10b Female wald"
  )
  expect_manual_row_approx(
    res, "^\\s*Joint\\s+2\\s+",
    c(16.13, 0.0003),
    tol = tol_contrast_wald, label = "Ex 10b Joint wald"
  )
  expect_manual_row_approx(
    res, "^\\s*\\(2 vs 1\\) Male\\s+",
    c(0.0541192, 0.0141706, 0.0263453, 0.081893),
    tol = tol_contrast_est, label = "Ex 10b Male contrast"
  )
  expect_manual_row_approx(
    res, "^\\s*\\(2 vs 1\\) Female\\s+",
    c(0.0191789, 0.0225516, -0.0250215, 0.0633793),
    tol = tol_contrast_est, label = "Ex 10b Female contrast"
  )
})

test_that("margins: Example 10c replay with coeflegend after post", {
  res <- run_manual_example(
    c(
      'use "margex.dta", clear',
      "logistic outcome i.sex i.group sex#group age",
      "margins sex, post",
      'display "E_CMD=" e(cmd)',
      'display "E_EST_CMD=" e(est_cmd)',
      'display "E_N=" e(N)',
      'display "E_K_MARGINS=" e(k_margins)',
      'display "E_PROP=" e(properties)',
      "margins, coeflegend"
    ),
    data = "margex"
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_identical(manual_tag(res, "E_CMD"), "margins")
  expect_identical(manual_tag(res, "E_EST_CMD"), "logistic")
  expect_equal(manual_num(res, "E_N"), 3000)
  expect_equal(manual_num(res, "E_K_MARGINS"), 1)
  expect_identical(manual_tag(res, "E_PROP"), "b V")
  expect_manual_output_match(res, "_b\\[0bn?\\.sex\\]")
  expect_manual_output_match(res, "_b\\[1\\.sex\\]")
})

test_that("margins: Example 11 tobit predict(ystar(.,90))", {
  res <- run_manual_example(
    c(
      'use "margex.dta", clear',
      "tobit ycn i.sex i.group sex#group age, ul(90)",
      "margins sex, predict(ystar(.,90))",
      'display "R_N=" r(N)',
      'display "R_K_PREDICT=" r(k_predict)',
      'display "R_P1_OPTS=" r(predict1_opts)'
    ),
    data = "margex"
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "Predictive margins\\s+Number of obs = 3,000")
  expect_manual_output_match(res, "Model VCE: OIM")
  expect_manual_output_match(res, "Expression: E\\(ycn\\*\\|ycn<90\\), predict\\(ystar\\(\\.,90\\)\\)")
  expect_manual_row_approx(
    res, "^\\s*Male\\s+",
    c(62.21804, 0.5996952, 103.75, 0.000, 61.04266, 63.39342),
    tol = tol_marg_mle, label = "Ex 11 Male"
  )
  expect_manual_row_approx(
    res, "^\\s*Female\\s+",
    c(78.34272, 0.4555278, 171.98, 0.000, 77.4499, 79.23553),
    tol = tol_marg_mle, label = "Ex 11 Female"
  )
  expect_equal(manual_num(res, "R_N"), 3000)
  expect_equal(manual_num(res, "R_K_PREDICT"), 1)
  expect_identical(manual_tag(res, "R_P1_OPTS"), "ystar(.,90)")
})

test_that("margins: Example 12a expression() without over()", {
  res <- run_manual_example(
    c(
      'use "margex.dta", clear',
      "tobit ycn i.sex i.group sex#group age, ul(90)",
      "margins, expression(3000*(predict(xb)-predict(ystar(.,90))))"
    ),
    data = "margex"
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "Expression:\\s+3000\\*\\(predict\\(xb\\)-predict\\(ystar\\(\\.,90\\)\\)\\)")
  # Stata manual reports 9,183 peaches saved (R MLE oracle: 9182.5935).
  expect_manual_row_approx(
    res, "^\\s*_cons\\s+",
    c(9182.5935),
    tol = 1.0, label = "Ex 12 peaches saved"
  )
})

test_that("margins: Example 12b over(sex) expression(predict(ystar(0,90))/predict(xb))", {
  res <- run_manual_example(
    c(
      'use "margex.dta", clear',
      "tobit ycn i.sex i.group sex#group age, ul(90)",
      "margins, over(sex) expression(predict(ystar(0,90))/predict(xb))"
    ),
    data = "margex"
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "Expression:\\s+predict\\(ystar\\(0,90\\)\\)/predict\\(xb\\)")
  expect_manual_output_match(res, "Over:\\s+sex")
  expect_manual_row_approx(
    res, "^\\s*Male\\s+",
    c(0.9811785, 0.0013037, 752.60, 0.000, 0.9786233, 0.9837338),
    tol = tol_marg_mle, label = "Ex 12 Male"
  )
  expect_manual_row_approx(
    res, "^\\s*Female\\s+",
    c(0.9419962, 0.0026175, 359.88, 0.000, 0.9368659, 0.9471265),
    tol = tol_marg_mle, label = "Ex 12 Female"
  )
})

test_that("margins: Example 16 average marginal effect dydx(treatment)", {
  res <- run_manual_example(
    c(
      'use "margex.dta", clear',
      "logistic outcome treatment##group age c.age#c.age treatment#c.age",
      "margins, dydx(treatment)",
      'display "R_DERIV=" r(derivatives)',
      'display "R_XVARS=" r(xvars)'
    ),
    data = "margex"
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "Average marginal effects\\s+Number of obs = 3,000")
  expect_manual_output_match(res, "dy/dx wrt:\\s+(?:1\\.)?treatment")
  expect_manual_row_approx(
    res, "^\\s*1\\.treatment\\s+",
    c(0.0385625, 0.0162848, 2.37, 0.018, 0.0066449, 0.0704801),
    tol = tol_marg_mle, label = "Ex 16 1.treatment"
  )
  expect_identical(manual_tag(res, "R_DERIV"), "dy/dx")
  expect_match(manual_tag(res, "R_XVARS"), "treatment")
})

test_that("margins: Example 17 average marginal effect of all covariates dydx(*)", {
  res <- run_manual_example(
    c(
      'use "margex.dta", clear',
      "logistic outcome treatment##group age c.age#c.age treatment#c.age",
      "margins, dydx(*)"
    ),
    data = "margex"
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "Average marginal effects\\s+Number of obs = 3,000")
  expect_manual_row_approx(
    res, "^\\s*1\\.treatment\\s+",
    c(0.0385625, 0.0162848, 2.37, 0.018, 0.0066449, 0.0704801),
    tol = tol_marg_mle, label = "Ex 17 1.treatment"
  )
  expect_manual_row_approx(
    res, "^\\s*2(?:\\.group)?\\s+",
    c(-0.0776906, 0.0181584, -4.28, 0.000, -0.1132805, -0.0421007),
    tol = tol_marg_mle, label = "Ex 17 2.group"
  )
  expect_manual_row_approx(
    res, "^\\s*3(?:\\.group)?\\s+",
    c(-0.1505652, 0.0400882, -3.76, 0.000, -0.2291366, -0.0719937),
    tol = tol_marg_mle, label = "Ex 17 3.group"
  )
  expect_manual_row_approx(
    res, "^\\s*age\\s+",
    c(0.0095868, 0.0007796, 12.30, 0.000, 0.0080589, 0.0111148),
    tol = tol_marg_mle, label = "Ex 17 age"
  )
})

test_that("margins: Example 18 conditional marginal effects over response surface", {
  res <- run_manual_example(
    c(
      'use "margex.dta", clear',
      "logistic outcome treatment##group age c.age#c.age treatment#c.age",
      "margins group, dydx(treatment) at(age=(20(10)60))"
    ),
    data = "margex"
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "Conditional marginal effects\\s+Number of obs = 3,000")
  expect_manual_row_approx(
    res, "^\\s*1\\s+1\\s+",
    c(-0.0208409, 0.0152862, -1.36, 0.173, -0.0508013, 0.0091196),
    tol = tol_marg_mle, label = "Ex 18 _at=1 group=1"
  )
  expect_manual_row_approx(
    res, "^\\s*1\\s+2\\s+",
    c(0.009324, 0.0059896, 1.56, 0.120, -0.0024155, 0.0210635),
    tol = tol_marg_mle, label = "Ex 18 _at=1 group=2"
  )
  expect_manual_row_approx(
    res, "^\\s*1\\s+3\\s+",
    c(0.0006558, 0.0048682, 0.13, 0.893, -0.0088856, 0.0101972),
    tol = tol_marg_mle, label = "Ex 18 _at=1 group=3"
  )
  expect_manual_row_approx(
    res, "^\\s*3\\s+2\\s+",
    c(0.1152235, 0.0209858, 5.49, 0.000, 0.074092, 0.156355),
    tol = tol_marg_mle, label = "Ex 18 _at=3 group=2"
  )
  expect_manual_row_approx(
    res, "^\\s*5\\s+2\\s+",
    c(0.3757777, 0.0578106, 6.50, 0.000, 0.2624709, 0.4890844),
    tol = tol_marg_mle, label = "Ex 18 _at=5 group=2"
  )
  expect_manual_row_approx(
    res, "^\\s*5\\s+3\\s+",
    c(0.1688268, 0.1642191, 1.03, 0.304, -0.1530368, 0.4906904),
    tol = tol_marg_mle, label = "Ex 18 _at=5 group=3"
  )
})

test_that("margins: R oracle reproduces predictive margins, atmeans, and at() predictions", {
  d <- as.data.frame(haven::read_dta(manual_data_path("margex")))
  expect_equal(nrow(d), 3000)

  m_ols <- lm(y ~ factor(sex) + factor(group), data = d)
  d_male <- d; d_male$sex <- 0
  d_female <- d; d_female$sex <- 1
  expect_equal(round(mean(predict(m_ols, newdata = d_male)), 5), 60.56034)
  expect_equal(round(mean(predict(m_ols, newdata = d_female)), 5), 78.88236)

  m_logit <- glm(outcome ~ factor(sex) + factor(group), data = d, family = binomial("logit"))
  expect_equal(round(mean(predict(m_logit, newdata = d_male, type = "response")), 7), 0.1286796)
  expect_equal(round(mean(predict(m_logit, newdata = d_female, type = "response")), 7), 0.1905087)

  expect_equal(round(as.numeric(prop.table(table(d$group))), 7),
               c(0.3996667, 0.3726667, 0.2276667))
  Xbar <- colMeans(model.matrix(m_logit))
  b <- coef(m_logit)
  X_male <- Xbar; X_male["factor(sex)1"] <- 0
  X_female <- Xbar; X_female["factor(sex)1"] <- 1
  expect_equal(round(plogis(sum(b * X_male)), 7), 0.0966105)
  expect_equal(round(plogis(sum(b * X_female)), 7), 0.1508362)

  m_int <- glm(outcome ~ factor(sex) * factor(group) + age, data = d, family = binomial("logit"))
  at_ages <- seq(30, 50, 5)
  at_preds <- vapply(at_ages, function(a) {
    nd <- d; nd$age <- a
    mean(predict(m_int, newdata = nd, type = "response"))
  }, numeric(1))
  expect_equal(round(at_preds, 7), c(0.0499999, 0.0760050, 0.1133603, 0.1647365, 0.2315390))
  expect_equal(round(mean(predict(m_int, type = "response")), 7), 0.1696667)
})

# =============================================================================
# Expanded manual examples (Ex 4/7/10 variants, Ex 12-15, Ex 19-20,
# asbalanced / emptycells / predict(pr()) / manipulability)
# =============================================================================

test_that("margins: standalone Example 4/7/10 command forms", {
  res <- run_manual_example(
    c(
      'use "margex.dta", clear',
      "logistic outcome i.sex i.group",
      "margins group",
      "logistic outcome i.sex i.group sex#group age",
      "margins, at(age=(30 35 40 45 50))",
      "margins, over(sex) at(sex=(0 1))",
      "tobit ycn i.sex i.group sex#group age, ul(90)",
      "margins sex, expression(predict(ystar(.,90))/predict(xb))",
      "count"
    ),
    data = "margex"
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  # Ex 4 standalone margins group
  expect_manual_row_approx(
    res, "^\\s*1\\s+",
    c(0.2826207, 0.0146234, 19.33, 0.000, 0.2539593, 0.311282),
    tol = tol_marg_mle, label = "Ex 4 standalone group 1"
  )
  # Ex 7 explicit numlist age=(30 35 40 45 50)
  expect_manual_row_approx(res, "^\\s*1\\s+", c(0.0499999), tol = 1e-6, label = "Ex 7 explicit age=30")
  expect_manual_row_approx(res, "^\\s*5\\s+", c(0.2315390), tol = 1e-6, label = "Ex 7 explicit age=50")
  # Ex 10 without post
  expect_manual_row_approx(
    res, "^\\s*1#Male\\s+",
    c(0.0794393, 0.0062147, 12.78, 0.000, 0.0672586, 0.0916199),
    tol = tol_marg_mle, label = "Ex 10 no-post 1#Male"
  )
  expect_manual_row_approx(
    res, "^\\s*2#Female\\s+",
    c(0.2596538, 0.0104756, 24.79, 0.000, 0.2391219, 0.2801857),
    tol = tol_marg_mle, label = "Ex 10 no-post 2#Female"
  )
  # Ex 12 margins sex, expression(predict(ystar(.,90))/predict(xb)) — R MLE oracle
  expect_manual_row_approx(res, "^\\s*Male\\s+", c(0.9852690), tol = 1e-5, label = "Ex 12 sex=0 ratio")
  expect_manual_row_approx(res, "^\\s*Female\\s+", c(0.9376665), tol = 1e-5, label = "Ex 12 sex=1 ratio")
  expect_manual_output_match(res, "^\\s*3,000\\s*$")
})

test_that("margins: Example 13 multiple outcomes after mlogit", {
  res <- run_manual_example(
    c(
      'use "margex.dta", clear',
      "mlogit group i.sex age",
      "margins sex, predict(outcome(1))",
      "margins sex, predict(outcome(3))",
      "margins sex, predict(outcome(1)) predict(outcome(3))"
    ),
    data = "margex"
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  # Slice each margins block so Male/Female match the right outcome table.
  # R BFGS MLE oracle for mlogit group i.sex age (tol 2e-5 for minor BFGS/NR stopping diff)
  idx_o1 <- grep("predict\\(outcome\\(1\\)\\)$", res$lines)
  idx_o3 <- grep("predict\\(outcome\\(3\\)\\)$", res$lines)
  blk_o1 <- res$lines[idx_o1[1]:(idx_o3[1] - 1L)]
  blk_o3 <- res$lines[idx_o3[1]:length(res$lines)]
  expect_manual_row_approx(list(lines = blk_o1), "^\\s*Male\\s+", c(0.1939527), tol = 5e-5, label = "Ex 13 outcome(1) Male")
  expect_manual_row_approx(list(lines = blk_o1), "^\\s*Female\\s+", c(0.5863304), tol = 5e-5, label = "Ex 13 outcome(1) Female")
  expect_manual_row_approx(list(lines = blk_o3), "^\\s*Male\\s+", c(0.3455275), tol = 5e-5, label = "Ex 13 outcome(3) Male")
  expect_manual_row_approx(list(lines = blk_o3), "^\\s*Female\\s+", c(0.0635369), tol = 5e-5, label = "Ex 13 outcome(3) Female")
})

test_that("margins: Example 14 multiple equations after sureg", {
  res <- run_manual_example(
    c(
      'use "margex.dta", clear',
      "sureg (y = i.sex age) (distance = i.sex i.group)",
      "margins sex, predict(equation(y))",
      "margins sex, predict(equation(distance))",
      "margins sex, expression(predict(equation(y)) - predict(equation(distance)))"
    ),
    data = "margex"
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  # [R] margins Example 14 does not print numeric tables; these are exact
  # 1-step Zellner SUR FGLS values verified against R (not uncoupled OLS).
  idx_y <- grep("predict\\(equation\\(y\\)\\)$", res$lines)
  idx_d <- grep("predict\\(equation\\(distance\\)\\)$", res$lines)
  idx_diff <- grep("predict\\(equation\\(y\\)\\) - predict\\(equation\\(distance\\)\\)$", res$lines)
  blk_y <- res$lines[idx_y[1]:(idx_d[1] - 1L)]
  blk_d <- res$lines[idx_d[1]:(idx_diff[1] - 1L)]
  blk_diff <- res$lines[idx_diff[1]:length(res$lines)]
  expect_manual_row_approx(list(lines = blk_y), "^\\s*Male\\s+", c(62.70938), tol = 1e-3, label = "Ex 14 eq(y) Male")
  expect_manual_row_approx(list(lines = blk_y), "^\\s*Female\\s+", c(76.73905), tol = 1e-3, label = "Ex 14 eq(y) Female")
  expect_manual_row_approx(list(lines = blk_d), "^\\s*Male\\s+", c(62.26467), tol = 1e-3, label = "Ex 14 eq(distance) Male")
  expect_manual_row_approx(list(lines = blk_d), "^\\s*Female\\s+", c(54.91646), tol = 1e-3, label = "Ex 14 eq(distance) Female")
  expect_manual_row_approx(list(lines = blk_diff), "^\\s*Male\\s+", c(0.4447104), tol = 1e-3, label = "Ex 14 diff Male")
  expect_manual_row_approx(list(lines = blk_diff), "^\\s*Female\\s+", c(21.82259), tol = 1e-3, label = "Ex 14 diff Female")
})

test_that("margins: Example 15 out-of-sample margins with noesample (peach.dta)", {
  res <- run_manual_example(
    c(
      'use "margex.dta", clear',
      "tobit ycn i.sex i.group sex#group age, ul(90)",
      'use "peach.dta", clear',
      "margins sex, predict(ystar(.,90)) noesample",
      "count",
      "margins, exp(2727*(predict(xb)-predict(ystar(.,90)))) noesample"
    ),
    data = c("margex", "peach")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "Predictive margins\\s+Number of obs = 2,727")
  expect_manual_output_match(res, "Expression: E\\(ycn\\*\\|ycn<90\\), predict\\(ystar\\(\\.,90\\)\\)")
  expect_manual_row_approx(
    res, "^\\s*0\\s+",
    c(56.79774, 1.003731, 56.59, 0.000, 54.83046, 58.76502),
    tol = tol_marg_mle, label = "Ex 15 peach sex=0"
  )
  expect_manual_row_approx(
    res, "^\\s*1\\s+",
    c(75.02146, 0.6437446, 116.54, 0.000, 73.75974, 76.28317),
    tol = tol_marg_mle, label = "Ex 15 peach sex=1"
  )
  expect_manual_output_match(res, "^\\s*2,727\\s*$")
  expect_manual_row_approx(res, "^\\s*_cons\\s+", c(6408.3158), tol = 1.0, label = "Ex 15 peaches saved")
})

test_that("margins: Example 19 and 20 unconditional SEs after vce(robust)", {
  res19 <- run_manual_example(
    c(
      'use "margex.dta", clear',
      "logistic outcome i.sex i.group sex#group age, vce(robust)",
      "margins sex group, vce(unconditional)"
    ),
    data = "margex"
  )
  on.exit(unlink(res19$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res19$status, 0L, info = res19$output)
  expect_manual_output_match(res19, "Unconditional")
  expect_manual_row_approx(
    res19, "^\\s*Male\\s+",
    c(0.1600644, 0.0131685, 12.16, 0.000, 0.1342546, 0.1858743),
    tol = tol_marg_mle, label = "Ex 19 Male"
  )
  expect_manual_row_approx(
    res19, "^\\s*Female\\s+",
    c(0.1966902, 0.0104563, 18.81, 0.000, 0.1761963, 0.2171841),
    tol = tol_marg_mle, label = "Ex 19 Female"
  )
  expect_manual_row_approx(
    res19, "^\\s*1\\s+",
    c(0.2251302, 0.0127069, 17.72, 0.000, 0.200225, 0.2500354),
    tol = tol_marg_mle, label = "Ex 19 group 1"
  )
  expect_manual_row_approx(
    res19, "^\\s*2\\s+",
    c(0.150603, 0.0118399, 12.72, 0.000, 0.1273972, 0.1738088),
    tol = tol_marg_mle, label = "Ex 19 group 2"
  )
  expect_manual_row_approx(
    res19, "^\\s*3\\s+",
    c(0.0736157, 0.0343188, 2.15, 0.032, 0.0063522, 0.1408793),
    tol = tol_marg_mle, label = "Ex 19 group 3"
  )

  res20 <- run_manual_example(
    c(
      'use "margex.dta", clear',
      "logistic outcome treatment##group age c.age#c.age treatment#c.age, vce(robust)",
      "margins, dydx(*) vce(unconditional)"
    ),
    data = "margex"
  )
  on.exit(unlink(res20$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res20$status, 0L, info = res20$output)
  expect_manual_output_match(res20, "Unconditional")
  expect_manual_row_approx(
    res20, "^\\s*1\\.treatment\\s+",
    c(0.0385625, 0.0163872, 2.35, 0.019, 0.0064442, 0.0706808),
    tol = tol_marg_mle, label = "Ex 20 1.treatment"
  )
  expect_manual_row_approx(
    res20, "^\\s*2(?:\\.group)?\\s+",
    c(-0.0776906, 0.0179573, -4.33, 0.000, -0.1128863, -0.0424949),
    tol = tol_marg_mle, label = "Ex 20 2.group"
  )
  expect_manual_row_approx(
    res20, "^\\s*3(?:\\.group)?\\s+",
    c(-0.1505652, 0.0411842, -3.66, 0.000, -0.2312848, -0.0698456),
    tol = tol_marg_mle, label = "Ex 20 3.group"
  )
  expect_manual_row_approx(
    res20, "^\\s*age\\s+",
    c(0.0095868, 0.0007814, 12.27, 0.000, 0.0080553, 0.0111183),
    tol = tol_marg_mle, label = "Ex 20 age"
  )
})

test_that("margins: balancing with asbalanced, at(level=#), and standardization (acmemanuf.dta)", {
  res <- run_manual_example(
    c(
      'use "acmemanuf.dta", clear',
      "regress y pressure##temp",
      "margins, asbalanced",
      "margins",
      "margins, at(1.pressure=0.5 2.pressure=0.5 1.temp=0.333333 2.temp=0.333333 3.temp=0.333333)",
      "drop _all",
      "input pressure temp",
      "1 1",
      "1 2",
      "1 3",
      "2 1",
      "2 2",
      "2 3",
      "end",
      "margins, noesample"
    ),
    data = "acmemanuf"
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "Adjusted predictions\\s+Number of obs = 49")
  expect_manual_row_approx(
    res, "^\\s*_cons\\s+",
    c(115.3758, 1.530199, 75.40, 0.000, 112.2899, 118.4618),
    tol = c(1e-4, 1e-5, 1e-2, 1e-3, 1e-4, 1e-4), label = "acmemanuf asbalanced"
  )
  expect_manual_row_approx(
    res, "^\\s*_cons\\s+",
    c(109.9214, 1.422629, 77.27, 0.000, 107.0524, 112.7904),
    tol = c(1e-4, 1e-5, 1e-2, 1e-3, 1e-4, 1e-4), label = "acmemanuf unbalanced"
  )
  expect_manual_output_match(res, "Predictive margins\\s+Number of obs = 6")

  res_l <- run_manual_example(
    c(
      'use "acmemanuf.dta", clear',
      "logistic acceptable pressure##temp",
      "margins, asbalanced",
      "drop _all",
      "input pressure temp",
      "1 1",
      "1 2",
      "1 3",
      "2 1",
      "2 2",
      "2 3",
      "end",
      "margins, noesample"
    ),
    data = "acmemanuf"
  )
  on.exit(unlink(res_l$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res_l$status, 0L, info = res_l$output)
  # Manual p. 38: asbalanced = 0.680 (0.67992), standardization = 0.672 (0.67222)
  expect_manual_row_approx(res_l, "^\\s*_cons\\s+", c(0.67992), tol = 1e-4, label = "acmemanuf logit asbalanced")
  expect_manual_row_approx(res_l, "^\\s*_cons\\s+", c(0.67222), tol = 1e-4, label = "acmemanuf logit noesample")
})

test_that("margins: subset asbalanced, continuous covariates, and fvset design", {
  res <- run_manual_example(
    c(
      'use "margex.dta", clear',
      "regress y arm##sex sex##agegroup",
      "margins, at((asbalanced) arm)",
      "margins, at((asbalanced) arm agegroup)",
      "margins, at((asbalanced) arm agegroup sex)",
      "margins, at((asbalanced) _factor)",
      "logistic outcome i.arm i.sex c.distance c.ycn",
      "margins, asbalanced atmeans",
      "margins, at((asbalanced) _factor       (mean) _continuous)",
      "margins, at((asbalanced) arm sex)",
      "fvset design asbalanced arm sex",
      "regress y arm##sex sex##agegroup",
      "margins",
      "fvset clear arm sex"
    ),
    data = "margex"
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_row_approx(res, "^\\s*_cons\\s+", c(68.62919), tol = 1e-4, label = "asbal(arm)")
  expect_manual_row_approx(res, "^\\s*_cons\\s+", c(70.23644), tol = 1e-4, label = "asbal(arm agegroup)")
  expect_manual_row_approx(res, "^\\s*_cons\\s+", c(70.22494), tol = 1e-4, label = "asbal(all)")
  expect_manual_row_approx(res, "^\\s*_cons\\s+", c(0.110288), tol = 1e-5, label = "logit asbal atmeans")
})

test_that("margins: empty cells and emptycells(reweight) on estimability.dta", {
  res <- run_manual_example(
    c(
      'use "estimability.dta", clear',
      "regress y sex##group",
      "margins sex",
      "table sex group, nototals",
      "margins sex, asbalanced",
      "margins sex, asbalanced emptycells(reweight)"
    ),
    data = "estimability"
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "Number of obs = 69")
  expect_manual_row_approx(
    res, "^\\s*Male\\s+",
    c(21, 0.8500245, 24.71, 0.000, 19.30027, 22.69973),
    tol = c(1e-4, 1e-5, 1e-2, 1e-3, 1e-4, 1e-4), label = "estimability Male"
  )
  expect_manual_output_match(res, "Female\\s+\\.\\s+\\(not estimable\\)")
  expect_manual_row_approx(
    res, "^\\s*Male\\s+",
    c(21.91389, 1.119295, 19.58, 0.000, 19.67572, 24.15206),
    tol = c(1e-4, 1e-5, 1e-2, 1e-3, 1e-4, 1e-4), label = "estimability Male asbalanced"
  )
  expect_manual_output_match(res, "Empty cells:\\s+reweight")
  expect_manual_row_approx(
    res, "^\\s*Female\\s+",
    c(24.85185, 1.232304, 20.17, 0.000, 22.38771, 27.316),
    tol = c(1e-4, 1e-5, 1e-2, 1e-3, 1e-4, 1e-4), label = "estimability Female reweight"
  )
})

test_that("margins: predict(pr(10,20)) error r(498) and nose after regress", {
  res <- run_manual_example(
    c(
      'use "margex.dta", clear',
      "regress y i.sex i.group",
      "capture noisily margins sex, predict(pr(10,20))",
      'display "PR_RC=" _rc',
      "margins sex, predict(pr(10,20)) nose"
    ),
    data = "margex"
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_equal(manual_num(res, "PR_RC"), 498)
  expect_manual_output_match(res, "prediction is a function of possibly stochastic quantities other than e\\(b\\)")
})

test_that("margins: manipulability of Wald tests with df(.) and expression(predict(xb)^2)", {
  res <- run_manual_example(
    c(
      'use "margex.dta", clear',
      "replace y = y - 65",
      "regress y sex##group",
      "margins, df(.)",
      "margins, expression(predict(xb)^2)"
    ),
    data = "margex"
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  # Manual p. 47: z = 12.93 vs z = 12.57 (R oracle: 4.733567, 0.366204; 84.706053, 6.740783)
  expect_manual_row_approx(
    res, "^\\s*_cons\\s+",
    c(4.733567, 0.366204, 12.93),
    tol = c(1e-4, 1e-5, 1e-2), label = "manip df(.)"
  )
  expect_manual_row_approx(
    res, "^\\s*_cons\\s+",
    c(84.706053, 6.740783, 12.57),
    tol = c(1e-3, 1e-4, 1e-2), label = "manip xb^2"
  )
})
