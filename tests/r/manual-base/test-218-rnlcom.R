# Stata 19 Base Reference Manual — nlcom
# https://www.stata.com/manuals/rnlcom.pdf
#
# Basics:
#   use "regress.dta", clear
#   regress y x1 x2 x3
#   lincom _b[x2] - _b[x1]
#   nlcom _b[x2]/_b[x1]
#   nlcom (_b[x2]/_b[x1]) (_b[x3]/_b[x1]) (_b[x3]/_b[x2])
#   nlcom (ratio21:_b[x2]/_b[x1]) (ratio31:_b[x3]/_b[x1]) (ratio32:_b[x3]/_b[x2])
#   matrix list r(b)
#   matrix list r(V)
#
# Using the post option:
#   quietly nlcom (ratio21:_b[x2]/_b[x1]) (ratio31:_b[x3]/_b[x1]) (ratio32:_b[x3]/_b[x2]), post
#   matrix list e(b)
#   matrix list e(V)
#   nlcom
#   display _b[ratio31]
#   estat vce, correlation
#   test _b[ratio21] = 1
#   quietly regress y x1 x2 x3
#   testnl _b[x2]/_b[x1] = 1
#
# Example 1: Reparameterizing ML estimates for univariate data
#   use "trafint.dta", clear
#   summarize accidents
#   nbreg accidents
#   nbreg, coeflegend
#   nlcom (p:1/(1 + exp(_b[/lnalpha] + _b[_cons]))) (r:exp(-_b[/lnalpha]))
#
# nlcom versus eform:
#   use "airline.dta", clear
#   generate lnN = ln(n)
#   poisson injuries XYZowned lnN
#   poisson, irr
#   nlcom (E_XYZowned:exp(_b[XYZowned])) (E_lnN:exp(_b[lnN]))
#   nlcom (E_XYZowned:_b[XYZowned]) (E_lnN:_b[lnN]), eform

test_that("nlcom: manual Basics after regress with r() scalars and matrices", {
  res <- run_manual_example(
    c(
      'use "regress.dta", clear',
      "regress y x1 x2 x3",
      "lincom _b[x2] - _b[x1]",
      "nlcom _b[x2]/_b[x1]",
      "nlcom (_b[x2]/_b[x1]) (_b[x3]/_b[x1]) (_b[x3]/_b[x2])",
      "nlcom (ratio21:_b[x2]/_b[x1]) (ratio31:_b[x3]/_b[x1]) (ratio32:_b[x3]/_b[x2])",
      "matrix list r(b)",
      "matrix list r(V)",
      'display "R_N=" r(N)',
      'display "R_DFR=" r(df_r)',
      'display "RB_1=" %12.7f el(r(b),1,1)',
      'display "RB_2=" %12.8f el(r(b),1,2)',
      'display "RB_3=" %12.8f el(r(b),1,3)',
      'display "RV_11=" %12.8f el(r(V),1,1)',
      'display "RV_21=" %12.8f el(r(V),2,1)',
      'display "RV_22=" %12.8f el(r(V),2,2)',
      'display "RV_31=" %12.8f el(r(V),3,1)',
      'display "RV_32=" %12.8e el(r(V),3,2)',
      'display "RV_33=" %12.8e el(r(V),3,3)',
      'display "RT_R=" rowsof(r(table))',
      'display "RT_C=" colsof(r(table))'
    ),
    data = c("regress")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)

  # lincom comparison
  expect_manual_row_approx(
    res, "^\\s*\\(1\\)\\s+",
    c(0.7645682, 0.9950282, 0.77, 0.444, -1.20218, 2.731316),
    tol = c(1e-6, 1e-6, 1e-2, 1e-3, 1e-5, 1e-6), label = "lincom"
  )

  # Single unnamed nlcom
  expect_manual_output_match(res, "_nl_1:\\s+_b\\[x2\\]/_b\\[x1\\]")
  expect_manual_row_approx(
    res, "^\\s*_nl_1\\s+",
    c(1.524714, 0.9812848, 1.55, 0.120, -0.3985686, 3.447997),
    tol = c(1e-6, 1e-6, 1e-2, 1e-3, 1e-6, 1e-6), label = "_nl_1"
  )

  # Multiple labeled nlcom
  expect_manual_output_match(res, "ratio21:\\s+_b\\[x2\\]/_b\\[x1\\]")
  expect_manual_output_match(res, "ratio31:\\s+_b\\[x3\\]/_b\\[x1\\]")
  expect_manual_output_match(res, "ratio32:\\s+_b\\[x3\\]/_b\\[x2\\]")
  expect_manual_row_approx(
    res, "^\\s*ratio21\\s+",
    c(1.524714, 0.9812848, 1.55, 0.120, -0.3985686, 3.447997),
    tol = c(1e-6, 1e-6, 1e-2, 1e-3, 1e-6, 1e-6), label = "ratio21"
  )
  expect_manual_row_approx(
    res, "^\\s*ratio31\\s+",
    c(-0.0042131, 0.0033483, -1.26, 0.208, -0.0107756, 0.0023494),
    tol = c(1e-6, 1e-6, 1e-2, 1e-3, 1e-6, 1e-6), label = "ratio31"
  )
  expect_manual_row_approx(
    res, "^\\s*ratio32\\s+",
    c(-0.0027632, 0.0010695, -2.58, 0.010, -0.0048594, -0.000667),
    tol = c(1e-6, 1e-6, 1e-2, 1e-3, 1e-6, 1e-6), label = "ratio32"
  )

  # Stored r() scalars and matrices
  expect_equal(manual_num(res, "R_N"), 148)
  expect_equal(manual_num(res, "R_DFR"), 144)
  expect_equal(manual_num(res, "RB_1"), 1.5247143, tolerance = 1e-6)
  expect_equal(manual_num(res, "RB_2"), -0.00421315, tolerance = 1e-7)
  expect_equal(manual_num(res, "RB_3"), -0.00276324, tolerance = 1e-7)
  expect_equal(manual_num(res, "RV_11"), 0.96291982, tolerance = 1e-6)
  expect_equal(manual_num(res, "RV_21"), -0.00287781, tolerance = 1e-7)
  expect_equal(manual_num(res, "RV_22"), 0.00001121, tolerance = 1e-7)
  expect_equal(manual_num(res, "RV_31"), -0.00014234, tolerance = 1e-7)
  expect_equal(manual_num(res, "RV_32"), 2.137e-6, tolerance = 1e-8)
  expect_equal(manual_num(res, "RV_33"), 1.144e-6, tolerance = 1e-8)
  expect_equal(manual_num(res, "RT_R"), 9)
  expect_equal(manual_num(res, "RT_C"), 3)
})

test_that("nlcom: manual post option, e(), replay, estat vce, test, and testnl", {
  res <- run_manual_example(
    c(
      'use "regress.dta", clear',
      "quietly regress y x1 x2 x3",
      "quietly nlcom (ratio21:_b[x2]/_b[x1]) (ratio31:_b[x3]/_b[x1]) (ratio32:_b[x3]/_b[x2]), post",
      "matrix list e(b)",
      "matrix list e(V)",
      'display "E_CMD=" e(cmd)',
      'display "E_PROP=" e(properties)',
      'display "E_N=" e(N)',
      'display "E_DFR=" e(df_r)',
      'display "E_RANK=" e(rank)',
      'display "EB_3=" %12.8f _b[ratio31]',
      'display "EV_11=" %12.8f el(e(V),1,1)',
      'display "EV_21=" %12.8f el(e(V),2,1)',
      'display "EV_22=" %12.8f el(e(V),2,2)',
      'display "EV_31=" %12.8f el(e(V),3,1)',
      'display "EV_32=" %12.8e el(e(V),3,2)',
      'display "EV_33=" %12.8e el(e(V),3,3)',
      "nlcom",
      "estat vce, correlation",
      "test _b[ratio21] = 1",
      'display "T_CHI2=" %10.4f r(chi2)',
      'display "T_P=" %10.4f r(p)',
      "quietly regress y x1 x2 x3",
      "testnl _b[x2]/_b[x1] = 1",
      'display "TN_CHI2=" %10.4f r(chi2)',
      'display "TN_P=" %10.4f r(p)'
    ),
    data = c("regress")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)

  expect_identical(manual_tag(res, "E_CMD"), "nlcom")
  expect_identical(manual_tag(res, "E_PROP"), "b V")
  expect_equal(manual_num(res, "E_N"), 148)
  expect_equal(manual_num(res, "E_DFR"), 144)
  expect_equal(manual_num(res, "E_RANK"), 3)
  expect_equal(manual_num(res, "EB_3"), -0.00421315, tolerance = 1e-7)
  expect_equal(manual_num(res, "EV_11"), 0.96291982, tolerance = 1e-6)
  expect_equal(manual_num(res, "EV_21"), -0.00287781, tolerance = 1e-7)
  expect_equal(manual_num(res, "EV_22"), 0.00001121, tolerance = 1e-7)
  expect_equal(manual_num(res, "EV_31"), -0.00014234, tolerance = 1e-7)
  expect_equal(manual_num(res, "EV_32"), 2.137e-6, tolerance = 1e-8)
  expect_equal(manual_num(res, "EV_33"), 1.144e-6, tolerance = 1e-8)

  # Replay output
  expect_manual_row_approx(
    res, "^\\s*ratio21\\s+(?=1\\.52)",
    c(1.524714, 0.9812848, 1.55, 0.120, -0.3985686, 3.447997),
    tol = c(1e-6, 1e-6, 1e-2, 1e-3, 1e-6, 1e-6), label = "replay ratio21"
  )

  # estat vce, correlation
  expect_manual_output_match(res, "Correlation matrix of coefficients of nlcom model")
  expect_manual_row_approx(res, "^\\s*ratio31\\s+(?=-?0\\.)", c(-0.8759, 1.0000), tol = 1e-3, label = "corr ratio31")
  expect_manual_row_approx(res, "^\\s*ratio32\\s+(?=-?0\\.)", c(-0.1356, 0.5969, 1.0000), tol = 1e-3, label = "corr ratio32")

  # test _b[ratio21] = 1 matches testnl _b[x2]/_b[x1] = 1
  expect_manual_output_match(res, "chi2\\(\\s*1\\)\\s*=\\s*0\\.29")
  expect_manual_output_match(res, "Prob > chi2\\s*=\\s*0\\.5928")
  expect_equal(manual_num(res, "T_CHI2"), manual_num(res, "TN_CHI2"), tolerance = 1e-4)
  expect_equal(manual_num(res, "T_P"), 0.5928, tolerance = 1e-3)
  expect_equal(manual_num(res, "TN_P"), 0.5928, tolerance = 1e-3)
})

test_that("nlcom: manual example 1 reparameterizing univariate nbreg", {
  res <- run_manual_example(
    c(
      'use "trafint.dta", clear',
      "summarize accidents",
      "nbreg accidents",
      "nbreg, coeflegend",
      "nlcom (p:1/(1 + exp(_b[/lnalpha] + _b[_cons]))) (r:exp(-_b[/lnalpha]))",
      'display "R_N=" r(N)',
      'display "R_DFR=" r(df_r)',
      'display "RB_P=" %12.7f el(r(b),1,1)',
      'display "RB_R=" %12.7f el(r(b),1,2)',
      'display "RSE_P=" %12.7f sqrt(el(r(V),1,1))',
      'display "RSE_R=" %12.7f sqrt(el(r(V),2,2))'
    ),
    data = c("trafint")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)

  expect_manual_output_match(res, "p:\\s+1/\\(1 \\+ exp\\(_b\\[/lnalpha\\] \\+ _b\\[_cons\\]\\)\\)")
  expect_manual_output_match(res, "r:\\s+exp\\(-_b\\[/lnalpha\\]\\)")
  expect_manual_row_approx(
    res, "^\\s*p\\s+",
    c(0.0591157, 0.0292857, 2.02, 0.044, 0.0017168, 0.1165146),
    tol = c(1e-6, 1e-6, 1e-2, 1e-3, 1e-6, 1e-6), label = "p"
  )
  expect_manual_row_approx(
    res, "^\\s*r\\s+",
    c(0.8691474, 0.3639248, 2.39, 0.017, 0.1558679, 1.582427),
    tol = c(1e-6, 1e-6, 1e-2, 1e-3, 1e-6, 1e-6), label = "r"
  )

  expect_equal(manual_num(res, "R_N"), 12)
  expect_identical(manual_tag(res, "R_DFR"), ".")
  expect_equal(manual_num(res, "RB_P"), 0.0591157, tolerance = 1e-6)
  expect_equal(manual_num(res, "RB_R"), 0.8691474, tolerance = 1e-6)
  expect_equal(manual_num(res, "RSE_P"), 0.0292857, tolerance = 1e-6)
  expect_equal(manual_num(res, "RSE_R"), 0.3639248, tolerance = 1e-6)
})

test_that("nlcom: manual nlcom versus eform after poisson — exp()", {
  res <- run_manual_example(
    c(
      'use "airline.dta", clear',
      "generate lnN = ln(n)",
      "poisson injuries XYZowned lnN",
      "nlcom (E_XYZowned:exp(_b[XYZowned])) (E_lnN:exp(_b[lnN]))",
      'display "R1_N=" r(N)',
      'display "R1_B1=" %12.6f el(r(b),1,1)',
      'display "R1_B2=" %12.6f el(r(b),1,2)'
    ),
    data = c("airline")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)

  # Manual exp() inside nlcom (Wald test against 0, delta-method CI)
  expect_manual_row_approx(
    res, "^\\s*E_XYZowned\\s+(?=1\\.981921\\s+\\.7721322\\s+2\\.57)",
    c(1.981921, 0.7721322, 2.57, 0.010, 0.4685701, 3.495273),
    tol = c(1e-5, 1e-6, 1e-2, 1e-3, 1e-6, 1e-5), label = "nlcom exp XYZowned"
  )
  expect_manual_row_approx(
    res, "^\\s*E_lnN\\s+(?=4\\.154402\\s+1\\.547579\\s+2\\.68)",
    c(4.154402, 1.547579, 2.68, 0.007, 1.121203, 7.187602),
    tol = c(1e-5, 1e-5, 1e-2, 1e-3, 1e-5, 1e-5), label = "nlcom exp lnN"
  )

  expect_equal(manual_num(res, "R1_N"), 9)
  expect_equal(manual_num(res, "R1_B1"), 1.981921, tolerance = 1e-5)
  expect_equal(manual_num(res, "R1_B2"), 4.154402, tolerance = 1e-5)
})

test_that("nlcom: manual nlcom versus eform after poisson — poisson, irr and nlcom, eform", {
  res <- run_manual_example(
    c(
      'use "airline.dta", clear',
      "generate lnN = ln(n)",
      "poisson injuries XYZowned lnN",
      "poisson, irr",
      "nlcom (E_XYZowned:_b[XYZowned]) (E_lnN:_b[lnN]), eform",
      'display "R2_N=" r(N)',
      'display "R2_B1=" %12.6f el(r(b),1,1)',
      'display "R2_B2=" %12.6f el(r(b),1,2)'
    ),
    data = c("airline")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)

  # poisson, irr
  expect_manual_row_approx(
    res, "^\\s*XYZowned\\s+(?=1\\.98)",
    c(1.981921, 0.7721322, 1.76, 0.079, 0.9235678, 4.253085),
    tol = c(1e-5, 1e-6, 1e-2, 1e-3, 1e-6, 1e-5), label = "poisson irr XYZowned"
  )
  expect_manual_row_approx(
    res, "^\\s*lnN\\s+(?=4\\.15)",
    c(4.154402, 1.547579, 3.82, 0.000, 2.00181, 8.621728),
    tol = c(1e-5, 1e-5, 1e-2, 1e-3, 1e-5, 1e-5), label = "poisson irr lnN"
  )

  # nlcom, eform (Wald test against beta=0, transformed endpoints CI)
  expect_manual_output_match(res, "exp\\(b\\)")
  expect_manual_row_approx(
    res, "^\\s*E_XYZowned\\s+(?=1\\.981921\\s+\\.7721322\\s+1\\.76)",
    c(1.981921, 0.7721322, 1.76, 0.079, 0.9235678, 4.253085),
    tol = c(1e-5, 1e-6, 1e-2, 1e-3, 1e-6, 1e-5), label = "nlcom eform XYZowned"
  )
  expect_manual_row_approx(
    res, "^\\s*E_lnN\\s+(?=4\\.154402\\s+1\\.547579\\s+3\\.82)",
    c(4.154402, 1.547579, 3.82, 0.000, 2.00181, 8.621728),
    tol = c(1e-5, 1e-5, 1e-2, 1e-3, 1e-5, 1e-5), label = "nlcom eform lnN"
  )

  expect_equal(manual_num(res, "R2_N"), 9)
  # Note: r(b) stays in untransformed metric with eform option
  expect_equal(manual_num(res, "R2_B1"), 0.6840667, tolerance = 1e-5)
  expect_equal(manual_num(res, "R2_B2"), 1.424169, tolerance = 1e-5)
})
