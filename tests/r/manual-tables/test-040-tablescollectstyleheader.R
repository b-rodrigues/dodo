# Stata 19 Customizable Tables and Collected Results Reference Manual — collect style header
# https://www.stata.com/manuals/tablescollectstyleheader.pdf
#
# Remarks example:
#   . use https://www.stata-press.com/data/r19/nhanes2
#   . quietly: collect _r_b: regress bpsystol bmi
#   . quietly: collect _r_b: regress bpsystol bmi age
#   . collect style header result, level(hide)
#   . collect label levels cmdset 1 "Model 1" 2 "Model 2"
#   . collect label dim colname "Covariates", modify
#   . collect style header colname, level(value) title(label)
#   . collect layout (colname) (cmdset#result)
# Prints Model 1 / Model 2 headers without Coefficient, Covariates as title,
# and bmi, age, _cons values.
#
# Factor-variable continuation:
#   . quietly: collect _r_b: regress bpsystol bmi age i.female
#   . quietly: collect _r_b: regress bpsystol bmi c.age##i.female
#   . collect style row stack, nobinder
#   . collect style showbase off
#   . collect style header female, title(name)
#   . collect style header colname, fvlevels(hide)
#   . collect preview
# Prints bmi, age, female (no Male), female # age, _cons across Model 1-4.

test_that("collectstyleheader: manual example hides result header and relabels title", {
  res <- run_manual_example(
    c(
      'use "nhanes2.dta", clear',
      "collect clear",
      "quietly: collect _r_b: regress bpsystol bmi",
      "quietly: collect _r_b: regress bpsystol bmi age",
      "collect layout (colname) (cmdset#result)",
      "collect style header result, level(hide)",
      "collect preview",
      'collect label levels cmdset 1 "Model 1" 2 "Model 2"',
      "collect preview",
      'collect label dim colname "Covariates", modify',
      "collect style header colname, level(value) title(label)",
      "collect preview",
      "quietly: collect _r_b: regress bpsystol bmi age i.female",
      'collect label values cmdset 3 "Model 3"',
      "collect preview",
      "collect style row stack, nobinder",
      "collect style showbase off",
      "collect style header female, title(name)",
      "collect style header colname, fvlevels(hide)",
      "collect preview",
      "quietly: collect _r_b: regress bpsystol bmi c.age##i.female",
      'collect label values cmdset 4 "Model 4"',
      "collect preview",
      "collect style header, title(label)",
      "collect style header cmdset colname, title(label)"
    ),
    data = "nhanes2"
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "Model 1\\s+Model 2\\s+Model 3\\s+Model 4")
  expect_manual_output_match(res, "Covariates")
  expect_manual_output_match(res, "bmi\\s+1\\.656894\\s+1\\.304128\\s+1\\.305773\\s+1\\.264658")
  expect_manual_output_match(res, "age\\s+\\.5883367\\s+\\.589271\\s+\\.4390171")
  expect_manual_output_match(res, "female\\s+-4\\.063319\\s+-17\\.78472")
  expect_manual_output_match(res, "female # age\\s+\\.288516")
  expect_manual_output_match(res, "_cons\\s+88\\.56855\\s+69\\.58451\\s+71\\.63197\\s+79\\.8064")
})

test_that("collectstyleheader: manual example hides base factor levels and names interaction", {
  res <- run_manual_example(
    c(
      'use "nhanes2.dta", clear',
      "collect clear",
      "quietly: collect _r_b: regress bpsystol bmi",
      "quietly: collect _r_b: regress bpsystol bmi age",
      "quietly: collect _r_b: regress bpsystol bmi age i.female",
      'collect label values cmdset 3 "Model 3"',
      "quietly: collect _r_b: regress bpsystol bmi c.age##i.female",
      'collect label values cmdset 4 "Model 4"',
      'collect label levels cmdset 1 "Model 1" 2 "Model 2"',
      'collect label dim colname "Covariates", modify',
      "collect style header colname, level(value) title(label)",
      "collect style row stack, nobinder",
      "collect style showbase off",
      "collect style header female, title(name)",
      "collect style header colname, fvlevels(hide)",
      "collect layout (colname) (cmdset#result)"
    ),
    data = "nhanes2"
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "Model 1\\s+Model 2\\s+Model 3\\s+Model 4")
  expect_manual_output_match(res, "Covariates")
  expect_manual_output_match(res, "bmi\\s+1\\.656894\\s+1\\.304128\\s+1\\.305773\\s+1\\.264658")
  expect_manual_output_match(res, "age\\s+\\.5883367\\s+\\.589271\\s+\\.4390171")
  expect_manual_output_match(res, "female\\s+-4\\.063319\\s+-17\\.78472")
  expect_manual_output_match(res, "female # age\\s+\\.288516")
  expect_manual_output_match(res, "_cons\\s+88\\.56855\\s+69\\.58451\\s+71\\.63197\\s+79\\.8064")
  expect_manual_output_no_match(res, "\\bMale\\b")
})

test_that("collectstyleheader: R oracle confirms the regression coefficients", {
  d <- manual_read_df("nhanes2")
  fit1 <- lm(bpsystol ~ bmi + age, data = d)
  expect_equal(unname(coef(fit1)[c("bmi", "age", "(Intercept)")]),
               c(1.304128, 0.5883367, 69.58451), tolerance = 1e-5)
  fit2 <- lm(bpsystol ~ bmi + age + factor(female) + age:factor(female), data = d)
  expect_equal(unname(coef(fit2)[c("bmi", "age", "(Intercept)")]),
               c(1.264658, 0.4390171, 79.8064), tolerance = 1e-5)
})
