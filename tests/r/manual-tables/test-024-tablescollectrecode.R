# Stata 19 Customizable Tables and Collected Results Reference Manual — collect recode
# https://www.stata.com/manuals/tablescollectrecode.pdf
#
# Manual example:
#   . use https://www.stata-press.com/data/r19/nhanes2
#   . quietly table (result colname) (statcmd),
#       command(regress bpsystol age weight)
#       command(regress bpdiast age weight)
#       statistic(mean bpsystol bpdiast) nformat(%6.3f)
#   . collect style header statcmd, level(value)
#   . collect preview
#   . collect recode statcmd 3 = 1, fortags(var[bpsystol])
#   (1 items recoded in collection Table)
#   . collect recode statcmd 3 = 2, fortags(var[bpdiast])
#   (1 items recoded in collection Table)
#   . collect recode colname bpsystol = mean
#   . collect recode colname bpdiast = mean
#   . collect label levels statcmd 1 "Systolic BP" 2 "Diastolic BP", modify
#   . collect style header statcmd, level(label)
#   . collect label levels result mean "Mean of dependent variable" _r_b "Coefficients", modify
#   . collect style header colname[mean], level(hide)
# Stored results: s(collection), s(dimname), s(k recoded).

test_that("collectrecode: manual example recodes levels and prints the expected table", {
  res <- run_manual_example(
    c(
      'use "nhanes2.dta", clear',
      "collect clear",
      "quietly table (result colname) (statcmd), command(regress bpsystol age weight) command(regress bpdiast age weight) statistic(mean bpsystol bpdiast) nformat(%6.3f)",
      "collect style header statcmd, level(value)",
      "collect preview",
      "collect recode statcmd 3 = 1, fortags(var[bpsystol])",
      'display "K1=" s(k recoded)',
      'display "COLL=" s(collection)',
      'display "DIM=" s(dimname)',
      "collect recode statcmd 3 = 2, fortags(var[bpdiast])",
      "collect preview",
      "collect recode colname bpsystol = mean",
      "collect recode colname bpdiast = mean",
      "collect preview",
      'collect label levels statcmd 1 "Systolic BP" 2 "Diastolic BP", modify',
      "collect style header statcmd, level(label)",
      'collect label levels result mean "Mean of dependent variable" _r_b "Coefficients", modify',
      "collect style header colname[mean], level(hide)",
      "collect preview"
    ),
    data = "nhanes2"
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "1\\s+2\\s+3")
  expect_manual_output_match(res, "Systolic blood pressure\\s+130\\.882")
  expect_manual_output_match(res, "Diastolic blood pressure\\s+81\\.715")
  expect_manual_output_match(res, "Age \\(years\\)\\s+0\\.638\\s+0\\.188")
  expect_manual_output_match(res, "Weight \\(kg\\)\\s+0\\.407\\s+0\\.312")
  expect_manual_output_match(res, "Intercept\\s+71\\.271\\s+50\\.376")
  expect_manual_output_match(res, "1 items recoded in collection Table")
  expect_equal(manual_tag(res, "K1"), "1")
  expect_equal(manual_tag(res, "COLL"), "Table")
  expect_equal(manual_tag(res, "DIM"), "statcmd")
  expect_manual_output_match(res, "Systolic BP\\s+Diastolic BP")
  expect_manual_output_match(res, "Mean of dependent variable\\s+130\\.882\\s+81\\.715")
  expect_manual_output_match(res, "Coefficients")
  expect_manual_output_match(res, "Age \\(years\\)\\s+0\\.638\\s+0\\.188")
  expect_manual_output_match(res, "Weight \\(kg\\)\\s+0\\.407\\s+0\\.312")
  expect_manual_output_match(res, "Intercept\\s+71\\.271\\s+50\\.376")
})

test_that("collectrecode: R oracle confirms the means and regression coefficients", {
  d <- manual_read_df("nhanes2")
  expect_equal(mean(d$bpsystol, na.rm = TRUE), 130.882, tolerance = 5e-4)
  expect_equal(mean(d$bpdiast, na.rm = TRUE), 81.715, tolerance = 5e-4)
  fit1 <- lm(bpsystol ~ age + weight, data = d)
  fit2 <- lm(bpdiast ~ age + weight, data = d)
  expect_equal(unname(coef(fit1)[c("age", "weight", "(Intercept)")]),
               c(0.6379892, 0.4069041, 71.27096), tolerance = 1e-5)
  expect_equal(unname(coef(fit2)[c("age", "weight", "(Intercept)")]),
               c(0.188, 0.312, 50.376), tolerance = 5e-3)
})
