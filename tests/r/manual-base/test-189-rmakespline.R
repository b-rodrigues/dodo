# Stata 19 Base Reference Manual — makespline
# https://www.stata.com/manuals/rmakespline.pdf
#
# Covers every runnable offline example in the manual:
#   Example 1 (auto.dta, pp. 5-6): B-spline generation and naming
#     use "auto.dta", clear
#     makespline bspline price
#     describe _*
#     makespline bspline price mpg, replace
#     describe _*
#     makespline bspline price mpg, basis(autobasis)
#     describe auto*
#     makespline bspline mpg, basis(mpg1 mpg2 mpg3 mpg4 mpg5)
#     describe mpg1-mpg5
#   Example 2 (auto.dta, p. 7): Piecewise polynomial spline generation and naming
#     makespline piecewise mpg
#     describe *_sp*
#     makespline piecewise mpg price, basis(mpgsp pricesp) rescale(mpgrs pricers)
#     describe mpgsp mpgrs pricesp pricers
#     display "`r(regressors)'"
#   Example 3 (splines.dta, p. 8): Semiparametric estimation with poregress
#     use "splines.dta", clear
#     makespline bspline x2 x3, knots(8)
#     poregress y x1, controls(`r(regressors)')
#   Example 4 (auto.dta, pp. 9-10): Linear spline estimation and graphing
#     use "auto.dta", clear
#     makespline linear mpg, knots(3) basis(mpg)
#     regress price mpg mpg_* i.foreign
#     generate double xb = ...
#     generate xb_domestic = ...
#     generate xb_foreign = ...
#     twoway line xb_domestic mpg, lcolor(blue) lpattern(dash) sort ||
#            line xb_foreign mpg, lcolor(red) lpattern(dash_dot) sort ||
#            scatter price mpg if foreign==0, mcolor(blue%30) ||
#            scatter price mpg if foreign==1, mcolor(red%30)
#            xline(18 20 25)
#            title(Fitted values for domestic and foreign cars)
#            subtitle(Spline regression with knots at quartiles of mpg)
#     (Note: manual p. 10 prints `lpatter(dash_dot)`, a typo for `lpattern(dash_dot)`.)

test_that("makespline: example 1 B-spline naming and stored results (auto.dta, pp. 5-6)", {
  res <- run_manual_example(
    c(
      'use "auto.dta", clear',
      "makespline bspline price",
      'display "EX1A_NK=" r(N_knots)',
      'display "EX1A_LOCAL=" r(local)',
      'display "EX1A_EPS=" r(bsepsilon)',
      'display "EX1A_BASIS=" r(basis)',
      'display "EX1A_REG=" r(regressors)',
      'display "EX1A_BN1=" r(basisnames1)',
      "capture confirm matrix r(minmax)",
      'display "EX1A_HAS_MM=" (_rc == 0)',
      "capture confirm matrix r(knots)",
      'display "EX1A_HAS_KNOTS=" (_rc == 0)',
      "describe _*",
      "makespline bspline price mpg, replace",
      'display "EX1B_NK=" r(N_knots)',
      'display "EX1B_BN1=" r(basisnames1)',
      'display "EX1B_BN2=" r(basisnames2)',
      "describe _*",
      "makespline bspline price mpg, basis(autobasis)",
      'display "EX1C_BN1=" r(basisnames1)',
      'display "EX1C_BN2=" r(basisnames2)',
      "describe auto*",
      "makespline bspline mpg, basis(mpg1 mpg2 mpg3 mpg4 mpg5)",
      'display "EX1D_BN1=" r(basisnames1)',
      "describe mpg1-mpg5"
    )
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)

  # Stored results from first call (manual p. 10)
  expect_equal(manual_num(res, "EX1A_NK"), 1)
  expect_equal(manual_num(res, "EX1A_LOCAL"), 0)
  expect_equal(manual_num(res, "EX1A_EPS"), 0.01, tolerance = 1e-12)
  expect_identical(manual_tag(res, "EX1A_BASIS"), "bspline")
  expect_identical(
    manual_tag(res, "EX1A_BN1"),
    "_bsp_1_1 _bsp_1_2 _bsp_1_3 _bsp_1_4 _bsp_1_5"
  )
  expect_equal(manual_num(res, "EX1A_HAS_MM"), 1)
  expect_equal(manual_num(res, "EX1A_HAS_KNOTS"), 1)

  # describe _* after single variable (p. 5)
  for (i in 1:5) {
    expect_manual_output_match(
      res,
      sprintf("_bsp_1_%d\\s+double\\s+%%10\\.0g\\s+B-spline basis term %d for price", i, i)
    )
  }

  # describe _* after two variables with replace (p. 6)
  expect_equal(manual_num(res, "EX1B_NK"), 1)
  for (i in 1:5) {
    expect_manual_output_match(
      res,
      sprintf("_bsp_2_%d\\s+double\\s+%%10\\.0g\\s+B-spline basis term %d for mpg", i, i)
    )
  }

  # describe auto* with stub basis(autobasis) (p. 6)
  for (i in 1:5) {
    expect_manual_output_match(
      res,
      sprintf("autobasis_1_%d\\s+double\\s+%%10\\.0g\\s+B-spline basis term %d for price", i, i)
    )
    expect_manual_output_match(
      res,
      sprintf("autobasis_2_%d\\s+double\\s+%%10\\.0g\\s+B-spline basis term %d for mpg", i, i)
    )
  }

  # describe mpg1-mpg5 with explicit newvarlist (p. 6)
  for (i in 1:5) {
    expect_manual_output_match(
      res,
      sprintf("mpg%d\\s+double\\s+%%10\\.0g\\s+B-spline basis term %d for mpg", i, i)
    )
  }
})

test_that("makespline: example 2 piecewise polynomial splines and r(regressors) (auto.dta, p. 7)", {
  res1 <- run_manual_example(
    c(
      'use "auto.dta", clear',
      "makespline piecewise mpg",
      'display "EX2A_NK=" r(N_knots)',
      'display "EX2A_BASIS=" r(basis)',
      'display "EX2A_REG=" r(regressors)',
      "describe *_sp*"
    )
  )
  on.exit(unlink(res1$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res1$status, 0L, info = res1$output)
  expect_equal(manual_num(res1, "EX2A_NK"), 1)
  expect_identical(manual_tag(res1, "EX2A_BASIS"), "piecewise")
  expect_manual_output_match(res1, "_rs_sp_1\\s+double\\s+%10\\.0g\\s+mpg rescaled to \\[0,1\\]")
  expect_manual_output_match(res1, "_sp_1_1\\s+double\\s+%10\\.0g\\s+Piecewise polynomial basis term 1\\s*for mpg")

  res2 <- run_manual_example(
    c(
      'use "auto.dta", clear',
      "makespline piecewise mpg price, basis(mpgsp pricesp) rescale(mpgrs pricers)",
      'display "EX2B_REG=`r(regressors)\'"',
      "describe mpgsp mpgrs pricesp pricers"
    )
  )
  on.exit(unlink(res2$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res2$status, 0L, info = res2$output)
  expect_manual_output_match(res2, "mpgsp\\s+double\\s+%10\\.0g\\s+Piecewise polynomial basis term 1\\s*for mpg")
  expect_manual_output_match(res2, "mpgrs\\s+double\\s+%10\\.0g\\s+mpg rescaled to \\[0,1\\]")
  expect_manual_output_match(res2, "pricesp\\s+double\\s+%10\\.0g\\s+Piecewise polynomial basis term 1\\s*for price")
  expect_manual_output_match(res2, "pricers\\s+double\\s+%10\\.0g\\s+price rescaled to \\[0,1\\]")
  expect_identical(
    manual_tag(res2, "EX2B_REG"),
    "c.(c.mpgrs##c.mpgrs##c.mpgrs mpgsp)##c.(c.pricers##c.pricers##c.pricers pricesp)"
  )
})

test_that("makespline: example 3 semiparametric estimation with poregress (splines.dta, p. 8)", {
  res <- run_manual_example(
    c(
      'use "splines.dta", clear',
      "makespline bspline x2 x3, knots(8)",
      'display "EX3_NK=" r(N_knots)',
      'display "EX3_BASIS=" r(basis)',
      'display "EX3_BN1=" r(basisnames1)',
      'display "EX3_BN2=" r(basisnames2)',
      'poregress y x1, controls(`r(regressors)\')',
      'display "EX3_EN=" e(N)'
    ),
    data = c("splines")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_equal(manual_num(res, "EX3_NK"), 8)
  expect_identical(manual_tag(res, "EX3_BASIS"), "bspline")

  bn1 <- strsplit(trimws(manual_tag(res, "EX3_BN1")), "\\s+")[[1]]
  bn2 <- strsplit(trimws(manual_tag(res, "EX3_BN2")), "\\s+")[[1]]
  expect_length(bn1, 12L)
  expect_length(bn2, 12L)

  expect_manual_output_match(res, "Number of obs\\s*=\\s*5,000")
  expect_manual_output_match(res, "Number of controls\\s*=\\s*168")
  expect_manual_output_match(res, "Number of selected controls\\s*=\\s*19")
  expect_manual_output_match(res, "Wald chi2\\(1\\)\\s*=\\s*3535\\.78")
  expect_manual_output_match(res, "Prob > chi2\\s*=\\s*0\\.0000")
  expect_manual_row_approx(
    res,
    "^\\s*x1\\s+",
    c(2.951242, 0.049632, 59.46, 0.000, 2.853965, 3.048519),
    tol = c(5e-7, 5e-7, 0.005, 5e-4, 5e-7, 5e-7),
    label = "poregress x1"
  )
  expect_equal(manual_num(res, "EX3_EN"), 5000)
})

test_that("makespline: example 4 linear spline regression and twoway graph (auto.dta, pp. 9-10)", {
  res <- run_manual_example(
    c(
      'use "auto.dta", clear',
      "makespline linear mpg, knots(3) basis(mpg)",
      'display "EX4_NK=" r(N_knots)',
      'display "EX4_BASIS=" r(basis)',
      'display "EX4_LOCAL=" r(local)',
      "describe mpg*",
      "regress price mpg mpg_* i.foreign",
      'display "EX4_N=" e(N)',
      'display "EX4_R2=" e(r2)',
      'display "EX4_RMSE=" e(rmse)',
      "generate double xb = _b[_cons] + _b[1.foreign]*foreign + mpg*_b[mpg] + (mpg>18)*(mpg-18)*_b[mpg_1_1] + (mpg>20)*(mpg-20)*_b[mpg_1_2] + (mpg>25)*(mpg-25)*_b[mpg_1_3]",
      "generate xb_domestic = _b[_cons] + mpg*_b[mpg] + (mpg>18)*(mpg-18)*_b[mpg_1_1] + (mpg>20)*(mpg-20)*_b[mpg_1_2] + (mpg>25)*(mpg-25)*_b[mpg_1_3]",
      "generate xb_foreign = _b[_cons] + _b[1.foreign] + mpg*_b[mpg] + (mpg>18)*(mpg-18)*_b[mpg_1_1] + (mpg>20)*(mpg-20)*_b[mpg_1_2] + (mpg>25)*(mpg-25)*_b[mpg_1_3]",
      "twoway line xb_domestic mpg, lcolor(blue) lpattern(dash) sort || line xb_foreign mpg, lcolor(red) lpattern(dash_dot) sort || scatter price mpg if foreign==0, mcolor(blue%30) || scatter price mpg if foreign==1, mcolor(red%30) xline(18 20 25) title(Fitted values for domestic and foreign cars) subtitle(Spline regression with knots at quartiles of mpg)",
      "graph export spline_ex4.svg, replace"
    )
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)

  # Stored results from makespline linear
  expect_equal(manual_num(res, "EX4_NK"), 3)
  expect_identical(manual_tag(res, "EX4_BASIS"), "linear")
  expect_equal(manual_num(res, "EX4_LOCAL"), 0)

  # ANOVA & fit header (manual p. 9)
  expect_manual_output_match(res, "Number of obs\\s*=\\s*74")
  expect_manual_output_match(res, "F\\(5,\\s*68\\)\\s*=\\s*13\\.49")
  expect_manual_output_match(res, "Prob > F\\s*=\\s*0\\.0000")
  expect_manual_output_match(res, "R-squared\\s*=\\s*0\\.4979")
  expect_manual_output_match(res, "Adj R-squared\\s*=\\s*0\\.4610")
  expect_manual_output_match(res, "Root MSE\\s*=\\s*2165\\.4")
  expect_manual_row_approx(res, "^\\s*Model\\s+", c(316201619, 5, 63240323.8), tol = c(1, 0, 0.1), label = "Model SS/df/MS")
  expect_manual_row_approx(res, "^\\s*Residual\\s+", c(318863777, 68, 4689173.19), tol = c(1, 0, 0.01), label = "Residual SS/df/MS")
  expect_manual_row_approx(res, "^\\s*Total\\s+", c(635065396, 73, 8699525.97), tol = c(1, 0, 0.01), label = "Total SS/df/MS")

  # Coefficient table (manual p. 9) — note: manual names the 3 linear spline basis terms mpg_1_1..mpg_1_3
  expect_manual_row_approx(
    res, "^\\s*mpg\\s+",
    c(-1330.299, 213.0425, -6.24, 0.000, -1755.419, -905.1798),
    tol = c(0.001, 0.0001, 0.005, 5e-4, 0.001, 0.0001),
    label = "mpg"
  )
  expect_manual_row_approx(
    res, "^\\s*mpg_1_1\\s+",
    c(1698.953, 622.5153, 2.73, 0.008, 456.7432, 2941.163),
    tol = c(0.001, 0.0001, 0.005, 5e-4, 0.0001, 0.001),
    label = "mpg_1_1"
  )
  expect_manual_row_approx(
    res, "^\\s*mpg_1_2\\s+",
    c(-622.9298, 651.5686, -0.96, 0.342, -1923.115, 677.2551),
    tol = c(0.0001, 0.0001, 0.005, 5e-4, 0.001, 0.0001),
    label = "mpg_1_2"
  )
  expect_manual_row_approx(
    res, "^\\s*mpg_1_3\\s+",
    c(139.4188, 277.0762, 0.50, 0.616, -413.4783, 692.3158),
    tol = c(0.0001, 0.0001, 0.005, 5e-4, 0.0001, 0.0001),
    label = "mpg_1_3"
  )
  expect_manual_row_approx(
    res, "^\\s*Foreign\\s+",
    c(1676.381, 609.4723, 2.75, 0.008, 460.1983, 2892.564),
    tol = c(0.001, 0.0001, 0.005, 5e-4, 0.0001, 0.001),
    label = "Foreign"
  )
  expect_manual_row_approx(
    res, "^\\s*_cons\\s+",
    c(28796.47, 3449.408, 8.35, 0.000, 21913.28, 35679.65),
    tol = c(0.01, 0.001, 0.005, 5e-4, 0.01, 0.01),
    label = "_cons"
  )

  # Stored e() scalars
  expect_equal(manual_num(res, "EX4_N"), 74)
  expect_equal(manual_num(res, "EX4_R2"), 0.4979, tolerance = 5e-5)
  expect_equal(manual_num(res, "EX4_RMSE"), 2165.4, tolerance = 0.05)

  # SVG structure check (manual p. 10)
  expect_manual_plot_saved(res, "spline_ex4.svg")
  svg_path <- file.path(res$workdir, "spline_ex4.svg")
  if (file.exists(svg_path)) {
    svg <- paste(readLines(svg_path, warn = FALSE), collapse = "\n")
    expect_true(grepl("<svg\\b", svg, perl = TRUE))
    expect_true(grepl("Fitted values for domestic and foreign cars", svg, fixed = TRUE))
    expect_true(grepl("Spline regression with knots at quartiles of mpg", svg, fixed = TRUE))
    expect_true(grepl('data-xline="18"', svg, fixed = TRUE))
    expect_true(grepl('data-xline="20"', svg, fixed = TRUE))
    expect_true(grepl('data-xline="25"', svg, fixed = TRUE))
    expect_equal(length(gregexpr("<path\\b", svg, perl = TRUE)[[1]]), 2L)
    expect_equal(length(gregexpr("<circle\\b", svg, perl = TRUE)[[1]]), 74L)
    expect_true(grepl(">xb_domestic<", svg, fixed = TRUE))
    expect_true(grepl(">xb_foreign<", svg, fixed = TRUE))
  }
})
