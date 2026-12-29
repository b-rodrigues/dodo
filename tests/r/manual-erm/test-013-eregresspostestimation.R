# Stata 19 Extended Regression Models Reference Manual — eregress postestimation
# https://www.stata.com/manuals/ermeregresspostestimation.pdf
#
# Full postestimation workflows from Examples 1a, 2b, 2c, and 7.

test_that("ERM manual 013 eregresspostestimation: Example 1a Billy margins match manual", {
  res <- run_manual_example(
    c(
      'use "class10.dta", clear',
      "eregress gpa income, endogenous(hsgpa = income i.hscomp)",
      'generate str name = "Billy" in 537',
      'display "LIST_BEGIN"',
      'list gpa hsgpa income hscomp if name=="Billy"',
      'display "M1_BEGIN"',
      'margins if name=="Billy", at(hsgpa=(2 3))',
      'display "M2_BEGIN"',
      'margins if name=="Billy", at(hsgpa=(2 3)) contrast(at(r) effects nowald)',
      'display "M3_BEGIN"',
      "margins, at(hsgpa=(2 3)) contrast(at(r) effects nowald)"
    ),
    data = "class10"
  )

  expect_identical(res$status, 0L, info = res$output)

  m1 <- manual_section(res, "M1_BEGIN", "M2_BEGIN")
  expect_manual_output_match(m1, "Number of obs\\s*=\\s*1")
  expect_manual_row_approx(m1, "^\\s*1\\s+", c(1.044564, 0.039223), tol = 1e-3, label = "ex1a Billy hsgpa=2")
  expect_manual_row_approx(m1, "^\\s*2\\s+", c(2.280432, 0.1214604), tol = 1e-3, label = "ex1a Billy hsgpa=3")

  m2 <- manual_section(res, "M2_BEGIN", "M3_BEGIN")
  expect_manual_row_approx(m2, "\\(2 vs 1\\)", c(1.235868, 0.133686, 9.24, 0.000), tol = 1e-3, label = "ex1a Billy contrast")

  m3 <- manual_section(res, "M3_BEGIN")
  expect_manual_output_match(m3, "Number of obs\\s*=\\s*1,528")
  expect_manual_row_approx(m3, "\\(2 vs 1\\)", c(1.235868, 0.133686, 9.24, 0.000), tol = 1e-3, label = "ex1a pop contrast")
})

test_that("ERM manual 013 eregresspostestimation: Example 2b and 2c estat teffects and marginsplots", {
  res <- run_manual_example(
    c(
      'use "wageed.dta", clear',
      "eregress wage c.age##c.age tenure, extreat(college) vce(robust)",
      'display "EX2B_ATET_BEGIN"',
      "estat teffects, atet",
      "eregress wage c.age##c.age tenure, entreat(college = i.peduc, povariance pocorrelation) vce(robust)",
      'display "EX2C_ATET_BEGIN"',
      "estat teffects, atet",
      "label drop tengrp",
      'label define tengrp 0 "0-3 years tenure" 4 "3-7 years tenure" 8 "Over 7 years tenure"',
      "label values tenuregrp tengrp",
      "margins college, over(agegrp tenuregrp) subpop(if college==1 & peduc==1) vce(unconditional)",
      "marginsplot, by(college) byopts(style(altleg))",
      'graph export "ex2c_fig1.svg", replace',
      "margins r.college, over(agegrp tenuregrp) subpop(if college==1 & peduc==1) vce(unconditional)",
      "marginsplot",
      'graph export "ex2c_fig2.svg", replace'
    ),
    data = "wageed"
  )

  expect_identical(res$status, 0L, info = res$output)

  ex2b <- manual_section(res, "EX2B_ATET_BEGIN", "EX2C_ATET_BEGIN")
  expect_manual_output_match(ex2b, "Subpop\\. no\\. obs\\s*=\\s*2,234")
  expect_manual_row_approx(ex2b, "\\(Yes vs No\\)", c(7.62719, 0.0863465), tol = 2e-3, label = "ex2b ATET")

  ex2c <- manual_section(res, "EX2C_ATET_BEGIN")
  expect_manual_output_match(ex2c, "Subpop\\. no\\. obs\\s*=\\s*2,234")
  expect_manual_row_approx(ex2c, "\\(Yes vs No\\)", c(5.238589, 0.2047014), tol = 3e-3, label = "ex2c ATET")

  expect_manual_plot_saved(res, "ex2c_fig1.svg")
  expect_manual_plot_saved(res, "ex2c_fig2.svg")
  expect_manual_plots_distinct(res, c("ex2c_fig1.svg", "ex2c_fig2.svg"))
})

test_that("ERM manual 013 eregresspostestimation: Example 7 xteregress marginsplots", {
  res <- run_manual_example(
    c(
      'use "nlswork.dta", clear',
      "xtset",
      "xteregress ln_wage age c.age#c.age i.not_smsa 2.race, endogenous(tenure = age c.age#c.age i.union 2.race i.south) vce(robust)",
      "margins, over(age) subpop(if (age>=18)*(age<=40)) vce(unconditional)",
      "marginsplot",
      'graph export "ex7_fig1.svg", replace',
      "margins, over(age) predict(xb) subpop(if (age>=18)*(age<=40)) vce(unconditional)",
      "marginsplot",
      'graph export "ex7_fig2.svg", replace'
    ),
    data = "nlswork"
  )

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_plot_saved(res, "ex7_fig1.svg")
  expect_manual_plot_saved(res, "ex7_fig2.svg")
  expect_manual_plots_distinct(res, c("ex7_fig1.svg", "ex7_fig2.svg"))
})
