# Stata 19 Customizable Tables and Collected Results Reference Manual — collect style table
# https://www.stata.com/manuals/tablescollectstyletable.pdf
#
# Example 1 Delimiters for dimensions
#   . use https://www.stata-press.com/data/r19/nhanes2
#   . quietly: collect _r_b _r_se: logit heartatk bpsystol bmi
#   . quietly: collect _r_b _r_se: logit heartatk bpsystol age
#   . collect layout () (cmdset) (colname[bpsystol]#result)
#   . collect style table, dimdelimiter(" : ")
#   . collect label levels cmdset 1 "Model 1 (BMI adjusted)"
#       2 "Model 2 (age adjusted)"
#   . collect style cell, halign(center)
#   . collect style column, extraspace(1)
#   . collect preview
# The initial headers use "Systolic blood pressure, Coefficient"; after the
# dimdelimiter style they use "Systolic blood pressure : Coefficient".
# Stored results: s(collection).

test_that("collectstyletable: manual example changes table header dimension delimiter", {
  res <- run_manual_example(
    c(
      'use "nhanes2.dta", clear',
      "collect clear",
      "quietly: collect _r_b _r_se: logit heartatk bpsystol bmi",
      "quietly: collect _r_b _r_se: logit heartatk bpsystol age",
      "collect layout () (cmdset) (colname[bpsystol]#result)",
      'collect style table, dimdelimiter(" : ")',
      'display "COLL=" s(collection)',
      'collect label levels cmdset 1 "Model 1 (BMI adjusted)" 2 "Model 2 (age adjusted)"',
      "collect style cell, halign(center)",
      "collect style column, extraspace(1)",
      "collect preview"
    ),
    data = "nhanes2"
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_equal(manual_tag(res, "COLL"), "default")
  expect_manual_output_match(res, "Systolic blood pressure, Coefficient")
  expect_manual_output_match(res, "Systolic blood pressure, Std\\. error")
  expect_manual_output_match(res, "\\.0155575\\s+-\\.0021038")
  expect_manual_output_match(res, "\\.0018229\\s+\\.0020584")
  expect_manual_output_match(res, "Systolic blood pressure : Coefficient")
  expect_manual_output_match(res, "Systolic blood pressure : Std\\. error")
  expect_manual_output_match(res, "Model 1 \\(BMI adjusted\\)\\s+Model 2 \\(age adjusted\\)")
  expect_manual_output_match(res, "\\.0155575\\s+-\\.0021038")
  expect_manual_output_match(res, "\\.0018229\\s+\\.0020584")
})

test_that("collectstyletable: R oracle confirms the two logit models", {
  d <- manual_read_df("nhanes2")
  fit1 <- summary(glm(heartatk ~ bpsystol + bmi, family = binomial, data = d))
  fit2 <- summary(glm(heartatk ~ bpsystol + age, family = binomial, data = d))
  expect_equal(unname(fit1$coefficients["bpsystol", 1]), 0.0155575, tolerance = 1e-5)
  expect_equal(unname(fit1$coefficients["bpsystol", 2]), 0.0018229, tolerance = 1e-5)
  expect_equal(unname(fit2$coefficients["bpsystol", 1]), -0.0021038, tolerance = 1e-5)
  expect_equal(unname(fit2$coefficients["bpsystol", 2]), 0.0020584, tolerance = 1e-5)
})
