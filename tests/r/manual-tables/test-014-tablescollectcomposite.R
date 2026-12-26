# Stata 19 Customizable Tables and Collected Results Reference Manual — collect composite
# https://www.stata.com/manuals/tablescollectcomposite.pdf
#
# Example 1: means and standard deviations table with ttest results.
#   . use https://www.stata-press.com/data/r19/nhanes2l
#   . table () (command),
#       command(ttest bpsystol, by(sex))
#       command(ttest tcresult, by(sex))
#       command(ttest tgresult, by(sex))
#   . collect label levels command 1 "Systolic BP"
#       2 "Cholesterol (mg/dL)" 3 "Triglycerides (mg/dL)", modify
#   . collect style header result, level(hide)
#   . collect style cell result, nformat(%6.2f)
#   . collect style cell result[p], nformat(%7.3f)
#   . collect layout (command) (result[mu_1 sd_1 mu_2 sd_2 p])
#   . collect composite define msd1 = mu_1 sd_1, delimiter(±) trim
#   . collect composite define msd2 = mu_2 sd_2, delimiter(±) trim
#   . collect label levels result msd1 "Males" msd2 "Females" p "p-value", modify
#   . collect style header result, level(label)
#   . collect layout (command) (result[msd1 msd2 p])
# Final table:
#   Systolic BP            132.89±20.99  129.07±25.13  0.000
#   Cholesterol (mg/dL)    213.17±45.98  221.74±51.95  0.000
#   Triglycerides (mg/dL)  154.63±112.30 133.85±77.58  0.000

test_that("collectcomposite: manual example 1 builds means and standard deviations", {
  res <- run_manual_example(
    c(
      'use "nhanes2l.dta", clear',
      "collect clear",
      "quietly: table () (command), command(ttest bpsystol, by(sex)) command(ttest tcresult, by(sex)) command(ttest tgresult, by(sex))",
      'collect label levels command 1 "Systolic BP" 2 "Cholesterol (mg/dL)" 3 "Triglycerides (mg/dL)", modify',
      "collect style header result, level(hide)",
      "collect style cell result, nformat(%6.2f)",
      "collect style cell result[p], nformat(%7.3f)",
      "collect layout (command) (result[mu_1 sd_1 mu_2 sd_2 p])",
      "collect composite define msd1 = mu_1 sd_1, delimiter(\u00b1) trim",
      "collect composite define msd2 = mu_2 sd_2, delimiter(\u00b1) trim",
      'collect label levels result msd1 "Males" msd2 "Females" p "p-value", modify',
      "collect style header result, level(label)",
      "collect layout (command) (result[msd1 msd2 p])"
    ),
    data = "nhanes2l"
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "Systolic BP\\s+132\\.89\\s+20\\.99\\s+129\\.07\\s+25\\.13\\s+0\\.000")
  expect_manual_output_match(res, "Cholesterol \\(mg/dL\\)\\s+213\\.17\\s+45\\.98\\s+221\\.74\\s+51\\.95\\s+0\\.000")
  expect_manual_output_match(res, "Triglycerides \\(mg/dL\\)\\s+154\\.63\\s+112\\.30\\s+133\\.85\\s+77\\.58\\s+0\\.000")
  expect_manual_output_match(res, "Males\\s+Females\\s+p-value")
  expect_manual_output_match(res, "Systolic BP\\s+132\\.89\u00b120\\.99\\s+129\\.07\u00b125\\.13\\s+0\\.000")
  expect_manual_output_match(res, "Cholesterol \\(mg/dL\\)\\s+213\\.17\u00b145\\.98\\s+221\\.74\u00b151\\.95\\s+0\\.000")
  expect_manual_output_match(res, "Triglycerides \\(mg/dL\\)\\s+154\\.63\u00b1112\\.30\\s+133\\.85\u00b177\\.58\\s+0\\.000")
})

test_that("collectcomposite: R oracle verifies the ttest group means and standard deviations", {
  d <- manual_read_df("nhanes2l")
  for (v in c("bpsystol", "tcresult", "tgresult")) {
    m1 <- mean(d[[v]][d$sex == 1], na.rm = TRUE)
    m2 <- mean(d[[v]][d$sex == 2], na.rm = TRUE)
    s1 <- sd(d[[v]][d$sex == 1], na.rm = TRUE)
    s2 <- sd(d[[v]][d$sex == 2], na.rm = TRUE)
    if (v == "bpsystol") {
      expect_equal(c(m1, s1, m2, s2), c(132.89, 20.99, 129.07, 25.13), tolerance = 5e-3)
    } else if (v == "tcresult") {
      expect_equal(c(m1, s1, m2, s2), c(213.17, 45.98, 221.74, 51.95), tolerance = 5e-3)
    } else {
      expect_equal(c(m1, s1, m2, s2), c(154.63, 112.30, 133.85, 77.58), tolerance = 5e-3)
    }
  }
})
