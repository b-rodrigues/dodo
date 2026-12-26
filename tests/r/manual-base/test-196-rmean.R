# Stata 19 Base Reference Manual — mean
# https://www.stata.com/manuals/rmean.pdf
#
# Covers Remarks and examples (Examples 1–4) and Stored results (e() and r(table)):
#   - Example 1: mean mpg1 mpg2; test mpg1 = mpg2 (fuel.dta)
#   - Example 2: matrix list e(V); stack + over(trt); test mpg@1.trt = mpg@2.trt (fuel.dta)
#   - Example 3: stdize(strata) stdweight(stdw) and nostdrescale (hbp.dta)
#   - Example 4: over(agegrp) / over(agegrp sex) and contrast (nhanes2.dta)
#   - Stored results: e() scalars/macros/matrices and r(table)

test_that("mean: Example 1 mean mpg1 mpg2, test mpg1 = mpg2, and e() stored results", {
  res <- run_manual_example(
    c(
      'use "fuel.dta"',
      "mean mpg1 mpg2",
      'display "E_N=" e(N)',
      'display "E_DFR=" e(df_r)',
      'display "E_KEQ=" e(k_eq)',
      'display "E_RANK=" e(rank)',
      'display "E_CMD=" e(cmd)',
      'display "E_VARLIST=" e(varlist)',
      'display "E_VCE=" e(vce)',
      'display "E_TITLE=" e(title)',
      'display "E_PROP=" e(properties)',
      "matrix list e(b)",
      "matrix list e(V)",
      "matrix list e(sd)",
      "matrix list e(_N)",
      "test mpg1 = mpg2",
      'display "T_F=" r(F)',
      'display "T_P=" r(p)',
      'display "T_DF=" r(df)',
      'display "T_DFR=" r(df_r)'
    ),
    data = c("fuel")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "Mean\\s+estimation\\s+Number\\s+of\\s+obs\\s+=\\s+12")
  expect_manual_row_approx(
    res, "^\\s*mpg1\\s+",
    c(21, 0.7881701, 19.26525, 22.73475),
    tol = 1e-5, label = "mpg1"
  )
  expect_manual_row_approx(
    res, "^\\s*mpg2\\s+",
    c(22.75, 0.9384465, 20.68449, 24.81551),
    tol = 1e-5, label = "mpg2"
  )

  # Stored e() scalars and macros
  expect_equal(manual_num(res, "E_N"), 12)
  expect_equal(manual_num(res, "E_DFR"), 11)
  expect_equal(manual_num(res, "E_KEQ"), 1)
  expect_equal(manual_num(res, "E_RANK"), 2)
  expect_identical(manual_tag(res, "E_CMD"), "mean")
  expect_identical(manual_tag(res, "E_VARLIST"), "mpg1 mpg2")
  expect_identical(manual_tag(res, "E_VCE"), "analytic")
  expect_identical(manual_tag(res, "E_TITLE"), "Mean estimation")
  expect_identical(manual_tag(res, "E_PROP"), "b V")

  # Stored e(b), e(V) (Example 2), e(sd), e(_N)
  expect_manual_row_approx(res, "^\\s*y1\\s+", c(21, 22.75), tol = 1e-6, label = "e(b)")
  expect_manual_row_approx(res, "^\\s*mpg1\\s+\\.621212", numeric(0), tol = 1e-7, label = "e(V) row 1 header")
  expect_manual_output_match(res, "mpg1\\s+\\.62121212")
  expect_manual_output_match(res, "mpg2\\s+\\.4469697\\s+\\.88068182")
  expect_manual_row_approx(res, "^\\s*r1\\s+2\\.73", numeric(0), tol = 1e-5, label = "e(sd) row")
  expect_manual_output_match(res, "r1\\s+12\\s+12")

  # test mpg1 = mpg2 output and r() stored results
  expect_manual_output_match(res, "\\(\\s*1\\)\\s+mpg1\\s+-\\s+mpg2\\s+=\\s+0")
  expect_manual_output_match(res, "F\\(\\s*1,\\s*11\\)\\s*=\\s*5\\.04")
  expect_manual_output_match(res, "Prob\\s+>\\s+F\\s*=\\s*0\\.0463")
  expect_equal(manual_num(res, "T_DF"), 1)
  expect_equal(manual_num(res, "T_DFR"), 11)
  expect_equal(manual_num(res, "T_F"), 5.04, tolerance = 5e-3, scale = 1)
  expect_equal(manual_num(res, "T_P"), 0.0463, tolerance = 5e-5, scale = 1)
})

test_that("mean: r(table) stored result after mean mpg1 mpg2", {
  res <- run_manual_example(
    c(
      'use "fuel.dta"',
      "mean mpg1 mpg2",
      "matrix list r(table)",
      'display "RT_B1=" r(table)[1,1]',
      'display "RT_B2=" r(table)[1,2]',
      'display "RT_SE1=" r(table)[2,1]',
      'display "RT_SE2=" r(table)[2,2]',
      'display "RT_LL1=" r(table)[5,1]',
      'display "RT_UL1=" r(table)[6,1]',
      'display "RT_DF1=" r(table)[7,1]'
    ),
    data = c("fuel")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "r\\(table\\)\\[\\d+,2\\]")
  expect_equal(manual_num(res, "RT_B1"), 21, tolerance = 1e-6, scale = 1)
  expect_equal(manual_num(res, "RT_B2"), 22.75, tolerance = 1e-6, scale = 1)
  expect_equal(manual_num(res, "RT_SE1"), 0.7881701, tolerance = 1e-6, scale = 1)
  expect_equal(manual_num(res, "RT_SE2"), 0.9384465, tolerance = 1e-6, scale = 1)
  expect_equal(manual_num(res, "RT_LL1"), 19.26525, tolerance = 1e-5, scale = 1)
  expect_equal(manual_num(res, "RT_UL1"), 22.73475, tolerance = 1e-5, scale = 1)
  expect_equal(manual_num(res, "RT_DF1"), 11)
})

test_that("mean: Example 2 exact manual stack + over(trt) syntax", {
  res <- run_manual_example(
    c(
      'use "fuel.dta"',
      "stack mpg1 mpg2, into(mpg) clear",
      "rename _stack trt",
      'label define trt_lab 1 "without" 2 "with"',
      "label values trt trt_lab",
      'label var trt "Fuel treatment"',
      "mean mpg, over(trt)",
      "matrix list e(V)",
      "test mpg@1.trt = mpg@2.trt",
      'display "T2_F=" r(F)',
      'display "T2_P=" r(p)',
      'display "T2_DF=" r(df)',
      'display "T2_DFR=" r(df_r)'
    ),
    data = c("fuel")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "Mean\\s+estimation\\s+Number\\s+of\\s+obs\\s+=\\s+24")
  expect_manual_row_approx(
    res, "^\\s*without\\s+",
    c(21, 0.7881701, 19.36955, 22.63045),
    tol = 1e-5, label = "without"
  )
  expect_manual_row_approx(
    res, "^\\s*with\\s+",
    c(22.75, 0.9384465, 20.80868, 24.69132),
    tol = 1e-5, label = "with"
  )
  expect_manual_output_match(res, "F\\(\\s*1,\\s*23\\)\\s*=\\s*2\\.04")
  expect_manual_output_match(res, "Prob\\s+>\\s+F\\s*=\\s*0\\.1667")
  expect_equal(manual_num(res, "T2_DF"), 1)
  expect_equal(manual_num(res, "T2_DFR"), 23)
  expect_equal(manual_num(res, "T2_F"), 2.04, tolerance = 5e-3, scale = 1)
  expect_equal(manual_num(res, "T2_P"), 0.1667, tolerance = 5e-5, scale = 1)
})

test_that("mean: Example 2 over(trt) via reshape long, e(V), and test r()", {
  res <- run_manual_example(
    c(
      'use "fuel.dta"',
      "gen id = _n",
      "reshape long mpg, i(id) j(trt)",
      'label define trt_lab 1 "without" 2 "with"',
      "label values trt trt_lab",
      'label var trt "Fuel treatment"',
      "mean mpg, over(trt)",
      'display "E_N=" e(N)',
      'display "E_NOVER=" e(N_over)',
      'display "E_OVER=" e(over)',
      'display "E_DFR=" e(df_r)',
      "matrix list e(V)",
      'display "V11=" e(V)[1,1]',
      'display "V12=" e(V)[1,2]',
      'display "V22=" e(V)[2,2]',
      "test mpg@1.trt = mpg@2.trt",
      'display "T2_F=" r(F)',
      'display "T2_P=" r(p)',
      'display "T2_DF=" r(df)',
      'display "T2_DFR=" r(df_r)'
    ),
    data = c("fuel")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "Mean\\s+estimation\\s+Number\\s+of\\s+obs\\s+=\\s+24")
  expect_manual_output_match(res, "c\\.mpg@trt")
  expect_manual_row_approx(
    res, "^\\s*without\\s+",
    c(21, 0.7881701, 19.36955, 22.63045),
    tol = 1e-5, label = "without"
  )
  expect_manual_row_approx(
    res, "^\\s*with\\s+",
    c(22.75, 0.9384465, 20.80868, 24.69132),
    tol = 1e-5, label = "with"
  )
  expect_equal(manual_num(res, "E_N"), 24)
  expect_equal(manual_num(res, "E_NOVER"), 2)
  expect_identical(manual_tag(res, "E_OVER"), "trt")
  expect_equal(manual_num(res, "E_DFR"), 23)
  expect_equal(manual_num(res, "V11"), 0.62121212, tolerance = 1e-7, scale = 1)
  expect_equal(manual_num(res, "V12"), 0, tolerance = 1e-12, scale = 1)
  expect_equal(manual_num(res, "V22"), 0.88068182, tolerance = 1e-7, scale = 1)
  expect_manual_output_match(res, "F\\(\\s*1,\\s*23\\)\\s*=\\s*2\\.04")
  expect_manual_output_match(res, "Prob\\s+>\\s+F\\s*=\\s*0\\.1667")
  expect_equal(manual_num(res, "T2_DF"), 1)
  expect_equal(manual_num(res, "T2_DFR"), 23)
  expect_equal(manual_num(res, "T2_F"), 2.04, tolerance = 5e-3, scale = 1)
  expect_equal(manual_num(res, "T2_P"), 0.1667, tolerance = 5e-5, scale = 1)
})

test_that("mean: Example 3 standardized means with stdize(), stdweight(), and nostdrescale", {
  res <- run_manual_example(
    c(
      'use "hbp.dta", clear',
      "egen strata = group(age race sex) if inlist(year, 1990, 1992)",
      "by strata, sort: gen stdw = _N",
      "mean hbp, over(city year) stdize(strata) stdweight(stdw)",
      'display "E_N=" e(N)',
      'display "E_NSTD=" e(N_stdize)',
      'display "E_STDIZE=" e(stdize)',
      'display "E_STDWT=" e(stdweight)',
      "mean hbp, over(city year) stdize(strata) stdweight(stdw) nostdrescale"
    ),
    data = c("hbp")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "N\\.\\s+of\\s+std\\s+strata\\s+=\\s+24")
  expect_manual_output_match(res, "Number\\s+of\\s+obs\\s+=\\s+455")
  expect_equal(manual_num(res, "E_N"), 455)
  expect_equal(manual_num(res, "E_NSTD"), 24)
  expect_identical(manual_tag(res, "E_STDIZE"), "strata")
  expect_identical(manual_tag(res, "E_STDWT"), "stdw")

  # Rescaled standardized means
  expect_manual_row_approx(res, "^\\s*1\\s+1990\\s+", c(0.058642, 0.0296273, 0.0004182, 0.1168657), tol = 1e-6, label = "std 1 1990")
  expect_manual_row_approx(res, "^\\s*1\\s+1992\\s+", c(0.0117647, 0.0113187, -0.0104789, 0.0340083), tol = 1e-6, label = "std 1 1992")
  expect_manual_row_approx(res, "^\\s*2\\s+1990\\s+", c(0.0488722, 0.0238958, 0.0019121, 0.0958322), tol = 1e-6, label = "std 2 1990")
  expect_manual_row_approx(res, "^\\s*2\\s+1992\\s+", c(0.014574, 0.007342, 0.0001455, 0.0290025), tol = 1e-6, label = "std 2 1992")
  expect_manual_row_approx(res, "^\\s*3\\s+1990\\s+", c(0.1011211, 0.0268566, 0.0483425, 0.1538998), tol = 1e-6, label = "std 3 1990")
  expect_manual_row_approx(res, "^\\s*3\\s+1992\\s+", c(0.0810577, 0.0227021, 0.0364435, 0.1256719), tol = 1e-6, label = "std 3 1992")
  expect_manual_row_approx(res, "^\\s*5\\s+1990\\s+", c(0.0277778, 0.0155121, -0.0027066, 0.0582622), tol = 1e-6, label = "std 5 1990")
  expect_manual_output_match(res, "5\\s+1992\\s+\\.0548926\\s+0\\s+\\.\\s+\\.")

  # nostdrescale standardized means
  expect_manual_row_approx(res, "^\\s*1\\s+1990\\s+", c(0.0073302, 0.0037034, 0.0000523, 0.0146082), tol = 1e-6, label = "nostd 1 1990")
  expect_manual_row_approx(res, "^\\s*1\\s+1992\\s+", c(0.0015432, 0.0014847, -0.0013745, 0.004461), tol = 1e-6, label = "nostd 1 1992")
  expect_manual_row_approx(res, "^\\s*2\\s+1990\\s+", c(0.0078814, 0.0038536, 0.0003084, 0.0154544), tol = 1e-6, label = "nostd 2 1990")
  expect_manual_row_approx(res, "^\\s*2\\s+1992\\s+", c(0.0025077, 0.0012633, 0.000025, 0.0049904), tol = 1e-6, label = "nostd 2 1992")
  expect_manual_row_approx(res, "^\\s*3\\s+1990\\s+", c(0.0155271, 0.0041238, 0.007423, 0.0236312), tol = 1e-6, label = "nostd 3 1990")
  expect_manual_row_approx(res, "^\\s*3\\s+1992\\s+", c(0.0081308, 0.0022772, 0.0036556, 0.012606), tol = 1e-6, label = "nostd 3 1992")
  expect_manual_row_approx(res, "^\\s*5\\s+1990\\s+", c(0.0039223, 0.0021904, -0.0003822, 0.0082268), tol = 1e-6, label = "nostd 5 1990")
  expect_manual_output_match(res, "5\\s+1992\\s+\\.0088735\\s+0\\s+\\.\\s+\\.")
})

test_that("mean: Example 4 over(agegrp) and contrast ar.agegrp#c.bpsystol", {
  res <- run_manual_example(
    c(
      'use "nhanes2.dta", clear',
      "mean bpsystol, over(agegrp)",
      'display "E_N=" e(N)',
      'display "E_NOVER=" e(N_over)',
      "contrast ar.agegrp#c.bpsystol, effects nowald"
    ),
    data = c("nhanes2")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "Number\\s+of\\s+obs\\s+=\\s+10,351")
  expect_equal(manual_num(res, "E_N"), 10351)
  expect_equal(manual_num(res, "E_NOVER"), 6)
  expect_manual_row_approx(res, "^\\s*20[-–]29\\s+", c(117.3466, 0.3247329, 116.71, 117.9831), tol = 1e-4, label = "agegrp 20-29")
  expect_manual_row_approx(res, "^\\s*30[-–]39\\s+", c(120.2374, 0.4095845, 119.4345, 121.0402), tol = 1e-4, label = "agegrp 30-39")
  expect_manual_row_approx(res, "^\\s*40[-–]49\\s+", c(126.9442, 0.532033, 125.9013, 127.9871), tol = 1e-4, label = "agegrp 40-49")
  expect_manual_row_approx(res, "^\\s*50[-–]59\\s+", c(135.6754, 0.6061842, 134.4872, 136.8637), tol = 1e-4, label = "agegrp 50-59")
  expect_manual_row_approx(res, "^\\s*60[-–]69\\s+", c(141.5227, 0.4433527, 140.6537, 142.3918), tol = 1e-4, label = "agegrp 60-69")
  expect_manual_row_approx(res, "^\\s*70\\+\\s+", c(148.1765, 0.8321116, 146.5454, 149.8076), tol = 1e-4, label = "agegrp 70+")

  expect_manual_output_match(res, "Contrasts\\s+of\\s+means")
  expect_manual_row_approx(res, "20[-–]29\\)\\s+", c(2.89081, 0.5226958, 5.53, 0.000, 1.866225, 3.915394), tol = 1e-2, label = "30-39 vs 20-29")
  expect_manual_row_approx(res, "30[-–]39\\)\\s+", c(6.706821, 0.6714302, 9.99, 0.000, 5.390688, 8.022954), tol = 1e-2, label = "40-49 vs 30-39")
  expect_manual_row_approx(res, "40[-–]49\\)\\s+", c(8.731263, 0.8065472, 10.83, 0.000, 7.150275, 10.31225), tol = 1e-2, label = "50-59 vs 40-49")
  expect_manual_row_approx(res, "50[-–]59\\)\\s+", c(5.847282, 0.7510133, 7.79, 0.000, 4.375151, 7.319413), tol = 1e-2, label = "60-69 vs 50-59")
  expect_manual_row_approx(res, "60[-–]69\\)\\s+", c(6.653743, 0.9428528, 7.06, 0.000, 4.80557, 8.501917), tol = 1e-2, label = "70+ vs 60-69")
})

test_that("mean: Example 4 over(agegrp sex) labeled rows and contrast r.sex#c.bpsystol@agegrp", {
  res <- run_manual_example(
    c(
      'use "nhanes2.dta", clear',
      "mean bpsystol, over(agegrp sex)",
      'display "E_N=" e(N)',
      'display "E_NOVER=" e(N_over)',
      "contrast r.sex#c.bpsystol@agegrp, effects nowald"
    ),
    data = c("nhanes2")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "Number\\s+of\\s+obs\\s+=\\s+10,351")
  expect_equal(manual_num(res, "E_N"), 10351)
  expect_equal(manual_num(res, "E_NOVER"), 12)
  expect_manual_output_match(res, "c\\.bpsystol@agegrp#sex")
  expect_manual_row_approx(res, "20[-–]29#Male\\s+", c(123.8862, 0.4528516, 122.9985, 124.7739), tol = 1e-4, label = "20-29#Male")
  expect_manual_row_approx(res, "20[-–]29#Female\\s+", c(111.2849, 0.3898972, 110.5206, 112.0492), tol = 1e-4, label = "20-29#Female")
  expect_manual_row_approx(res, "70\\+#Male\\s+", c(146.3951, 1.141126, 144.1583, 148.6319), tol = 1e-4, label = "70+#Male")
  expect_manual_row_approx(res, "70\\+#Female\\s+", c(149.6599, 1.189975, 147.3273, 151.9924), tol = 1e-4, label = "70+#Female")

  expect_manual_output_match(res, "Contrasts\\s+of\\s+means")
  expect_manual_row_approx(res, "^\\s*20[-–]29\\s+", c(-12.60132, 0.5975738, -21.09, 0.000, -13.77268, -11.42996), tol = 1e-2, label = "F vs M 20-29")
  expect_manual_row_approx(res, "^\\s*50[-–]59\\s+", c(-0.7699782, 1.209886, -0.64, 0.525, -3.141588, 1.601631), tol = 1e-2, label = "F vs M 50-59")
  expect_manual_row_approx(res, "^\\s*70\\+\\s+", c(3.264762, 1.648699, 1.98, 0.048, 0.0329927, 6.496531), tol = 1e-2, label = "F vs M 70+")
})
