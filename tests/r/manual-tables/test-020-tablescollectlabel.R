# Stata 19 Customizable Tables and Collected Results Reference Manual — collect label
# https://www.stata.com/manuals/tablescollectlabel.pdf
#
# Manual example:
#   . use https://www.stata-press.com/data/r19/nhanes2
#   . quietly: collect _r_b: regress bpsystol bmi
#   . quietly: collect _r_b: regress bpsystol bmi age
#   . collect layout (colname) (cmdset#result)
#   . collect label list colname
#   Collection: default
#    Dimension: colname
#        Label: Covariate names and column names
#   Level labels:
#        _cons Intercept
#          age Age (years)
#          bmi Body mass index (BMI)
#   . collect label levels colname _cons "Constant", modify
#   . collect label levels cmdset 1 "Model 1" 2 "Model 2"
#   . collect preview

test_that("collectlabel: manual example labels dimension levels and previews", {
  res <- run_manual_example(
    c(
      'use "nhanes2.dta", clear',
      "collect clear",
      "quietly: collect _r_b: regress bpsystol bmi",
      "quietly: collect _r_b: regress bpsystol bmi age",
      "collect layout (colname) (cmdset#result)",
      "collect label list colname",
      "collect label list cmdset, all",
      'collect label levels colname _cons "Constant", modify',
      'collect label levels cmdset 1 "Model 1" 2 "Model 2"',
      "collect preview"
    ),
    data = "nhanes2"
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "Collection: default")
  expect_manual_output_match(res, "Dimension: colname")
  expect_manual_output_match(res, "Label: Covariate names and column names")
  expect_manual_output_match(res, "_cons\\s+Intercept")
  expect_manual_output_match(res, "age\\s+Age \\(years\\)")
  expect_manual_output_match(res, "bmi\\s+Body mass index \\(BMI\\)")
  expect_manual_output_match(res, "Dimension: cmdset")
  expect_manual_output_match(res, "Label: Command results index")
  expect_manual_output_match(res, "Model 1\\s+Model 2")
  expect_manual_output_match(res, "Body mass index \\(BMI\\)\\s+1\\.656894\\s+1\\.304128")
  expect_manual_output_match(res, "Age \\(years\\)\\s+\\.5883367")
  expect_manual_output_match(res, "Constant\\s+88\\.56855\\s+69\\.58451")
})

test_that("collectlabel: label dim, save, use, drop, and list work as documented", {
  res <- run_manual_example(
    c(
      'use "nhanes2.dta", clear',
      "collect clear",
      "quietly: collect _r_b: regress bpsystol bmi age",
      'collect label dim colname "Covariates", modify',
      "collect label save mylabels",
      "collect label drop colname",
      "collect label use mylabels",
      "collect label list colname",
      'display "LABEL=" s(label)',
      'display "DIM=" s(dimname)'
    ),
    data = "nhanes2"
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_true(file.exists(file.path(res$workdir, "mylabels.stjson")))
  expect_manual_output_match(res, "Label: Covariates")
  expect_manual_output_match(res, "Body mass index \\(BMI\\)")
  expect_equal(manual_tag(res, "LABEL"), "Covariates")
  expect_equal(manual_tag(res, "DIM"), "colname")
})
