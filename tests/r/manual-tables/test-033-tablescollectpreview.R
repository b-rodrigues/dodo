# Stata 19 Customizable Tables and Collected Results Reference Manual — collect preview
# https://www.stata.com/manuals/tablescollectpreview.pdf
#
# Remarks example:
#   . use https://www.stata-press.com/data/r19/nhanes2
#   . quietly: collect _r_b: regress bpsystol bmi
#   . quietly: collect _r_b: regress bpsystol bmi age
#   . collect layout (colname) (cmdset#result)
#   . collect label levels cmdset 1 "Model 1" 2 "Model 2"
#   . collect preview
#   . collect style header result, level(hide)
#   . collect style column, extraspace(1)
#   . collect style cell, nformat(%6.2f)
#   . collect preview
# The final preview prints:
#   Model 1     Model 2
#   Body mass index (BMI)  1.66  1.30
#   Age (years)           0.59
#   Intercept             88.57 69.58

test_that("collectpreview: manual example prints styled previews", {
  res <- run_manual_example(
    c(
      'use "nhanes2.dta", clear',
      "collect clear",
      "quietly: collect _r_b: regress bpsystol bmi",
      "quietly: collect _r_b: regress bpsystol bmi age",
      "collect layout (colname) (cmdset#result)",
      'collect label levels cmdset 1 "Model 1" 2 "Model 2"',
      "collect preview",
      "collect style header result, level(hide)",
      "collect style column, extraspace(1)",
      "collect style cell, nformat(%6.2f)",
      "collect preview",
      'display "COLL=" s(collection)',
      'display "ROWS=" s(rows)',
      'display "COLS=" s(columns)',
      'display "KTABLES=" s(k tables)'
    ),
    data = "nhanes2"
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_equal(manual_tag(res, "COLL"), "default")
  expect_equal(manual_tag(res, "ROWS"), "colname")
  expect_equal(manual_tag(res, "COLS"), "cmdset#result")
  expect_equal(manual_tag(res, "KTABLES"), "1")
  expect_manual_output_match(res, "Model 1\\s+Model 2")
  expect_manual_output_match(res, "Coefficient")
  expect_manual_output_match(res, "Body mass index \\(BMI\\)\\s+1\\.656894\\s+1\\.304128")
  expect_manual_output_match(res, "Age \\(years\\)\\s+\\.5883367")
  expect_manual_output_match(res, "Intercept\\s+88\\.56855\\s+69\\.58451")
  expect_manual_output_match(res, "Body mass index \\(BMI\\)\\s+1\\.66\\s+1\\.30")
  expect_manual_output_match(res, "Age \\(years\\)\\s+0\\.59")
  expect_manual_output_match(res, "Intercept\\s+88\\.57\\s+69\\.58")
})

test_that("collectpreview: R oracle confirms the previewed regression coefficients", {
  d <- manual_read_df("nhanes2")
  fit1 <- lm(bpsystol ~ bmi, data = d)
  fit2 <- lm(bpsystol ~ bmi + age, data = d)
  expect_equal(unname(coef(fit1)[c("bmi", "(Intercept)")]),
               c(1.656894, 88.56855), tolerance = 1e-5)
  expect_equal(unname(coef(fit2)[c("bmi", "age", "(Intercept)")]),
               c(1.304128, 0.5883367, 69.58451), tolerance = 1e-5)
})
