# Stata 19 Customizable Tables and Collected Results Reference Manual — collect title
# https://www.stata.com/manuals/tablescollecttitle.pdf
#
# Example 1:
#   . use https://www.stata-press.com/data/r19/nhanes2l
#   . quietly: collect _r_b: regress bpsystol i.agegrp
#   . quietly: collect _r_b: regress bpsystol i.agegrp i.sex
#   . collect title "Models for systolic blood pressure"
#   . collect layout (colname) (cmdset#result)
# Prints the title and:
#   30- 39       2.89081   2.916153
#   40- 49      9.597631   9.603552
#   50- 59      18.32889   18.38803
#   60- 69      24.17618   24.18566
#   70+         30.82992   30.93702
#   Female                 -4.015163
#   Intercept    117.3466   119.4303

test_that("collecttitle: manual example adds a custom title to the table", {
  res <- run_manual_example(
    c(
      'use "nhanes2l.dta", clear',
      "collect clear",
      "quietly: collect _r_b: regress bpsystol i.agegrp",
      "quietly: collect _r_b: regress bpsystol i.agegrp i.sex",
      'collect title "Models for systolic blood pressure"',
      "collect layout (colname) (cmdset#result)"
    ),
    data = "nhanes2l"
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "Models for systolic blood pressure")
  expect_manual_output_match(res, "1\\s+2")
  expect_manual_output_match(res, "Coefficient\\s+Coefficient")
  expect_manual_output_match(res, "20[-–]\\s*29\\s+0\\s+0")
  expect_manual_output_match(res, "30[-–]\\s*39\\s+2\\.89081\\s+2\\.916153")
  expect_manual_output_match(res, "40[-–]\\s*49\\s+9\\.597631\\s+9\\.603552")
  expect_manual_output_match(res, "50[-–]\\s*59\\s+18\\.32889\\s+18\\.38803")
  expect_manual_output_match(res, "60[-–]\\s*69\\s+24\\.17618\\s+24\\.18566")
  expect_manual_output_match(res, "70\\+\\s+30\\.82992\\s+30\\.93702")
  expect_manual_output_match(res, "Male\\s+0")
  expect_manual_output_match(res, "Female\\s+-4\\.015163")
  expect_manual_output_match(res, "Intercept\\s+117\\.3466\\s+119\\.4303")
})

test_that("collecttitle: collect title, clear removes the custom title", {
  # Quick start: collect title "Model comparison"; collect title, clear
  res <- run_manual_example(
    c(
      'use "nhanes2l.dta", clear',
      "collect clear",
      "quietly: collect _r_b: regress bpsystol i.agegrp",
      'collect title "Model comparison"',
      "collect title, clear",
      "collect layout (colname) (result)"
    ),
    data = "nhanes2l"
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_no_match(res, "Model comparison")
  expect_manual_output_match(res, "30[-–]\\s*39\\s+2\\.89081")
})
