# Stata 19 Base Reference Manual — heckman postestimation
# https://www.stata.com/manuals/rheckmanpostestimation.pdf
#
# Example 1 compares Heckman and OLS fitted wages and tests OLS coefficients
# against true values:
#   heckman wage educ age, select(married children educ age) vce(cluster county)
#   predict heckwage
#   regress wage educ age
#   predict regwage
#   summarize heckwage regwage
#   generate truewage = 1 + .2*age + 1*educ
#   summarize truewage
#   test educ = 1
#   test age = .2
#
# Example 2 predicts conditional and zero-expectation wages:
#   heckman wage educ age, select(married children educ age)
#   predict hcndwage, ycond
#   summarize wage hcndwage if wage != .
#   predict hexpwage, yexpected
#   generate wage0 = wage
#   replace wage0 = 0 if wage == .
#   summarize hexpwage wage0

test_that("heckman postestimation: manual example 1 default predictions and OLS comparison", {
  res <- run_manual_example(
    c(
      'use "womenwk.dta", clear',
      "heckman wage educ age, select(married children educ age) vce(cluster county)",
      "predict heckwage",
      "regress wage educ age",
      "predict regwage",
      "summarize heckwage regwage",
      "generate truewage = 1 + .2*age + 1*educ",
      "summarize truewage",
      "test educ = 1",
      "test age = .2"
    ),
    data = "womenwk"
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)

  expect_manual_output_match(res, "\\(option xb assumed; fitted values\\)")
  expect_manual_output_match(res, "education\\s+\\.8965829\\s+\\.0498061\\s+18\\.00\\s+0\\.000\\s+\\.7988765\\s+\\.9942893")
  expect_manual_output_match(res, "age\\s+\\.1465739\\s+\\.0187135\\s+7\\.83\\s+0\\.000\\s+\\.109863\\s+\\.1832848")
  expect_manual_output_match(res, "_cons\\s+6\\.084875\\s+\\.8896182\\s+6\\.84\\s+0\\.000\\s+4\\.339679\\s+7\\.830071")
  # 1e-5 difference reflects exact MLE vs Stata default nrtolerance stopping (see test-132-rheckman.R).
  expect_manual_output_match(res, "heckwage\\s+2,000\\s+21\\.1553[23]\\s+3\\.8396(48|5)\\s+14\\.64791?\\s+32\\.85949")
  expect_manual_output_match(res, "regwage\\s+2,000\\s+23\\.12291\\s+3\\.241911\\s+17\\.98218\\s+32\\.66439")
  expect_manual_output_match(res, "truewage\\s+2,000\\s+21\\.3256\\s+3\\.797904\\s+15\\s+32\\.8")
  expect_manual_output_match(res, "\\( 1\\)\\s+education = 1")
  expect_manual_output_match(res, "F\\(\\s+1, 1340\\) =\\s+4\\.31")
  expect_manual_output_match(res, "Prob > F =\\s+0\\.0380")
  expect_manual_output_match(res, "\\( 1\\)\\s+age = \\.2")
  expect_manual_output_match(res, "F\\(\\s+1, 1340\\) =\\s+8\\.15")
  expect_manual_output_match(res, "Prob > F =\\s+0\\.0044")
})

test_that("heckman postestimation: manual example 2 ycond and yexpected predictions", {
  res <- run_manual_example(
    c(
      'use "womenwk.dta", clear',
      "heckman wage educ age, select(married children educ age)",
      "predict hcndwage, ycond",
      "summarize wage hcndwage if wage != .",
      "predict hexpwage, yexpected",
      "generate wage0 = wage",
      "replace wage0 = 0 if wage == .",
      "summarize hexpwage wage0"
    ),
    data = "womenwk"
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)

  expect_manual_output_match(res, "wage\\s+1,343\\s+23\\.69217\\s+6\\.305374\\s+5\\.88497\\s+45\\.80979")
  expect_manual_output_match(res, "hcndwage\\s+1,343\\s+23\\.68239\\s+3\\.33508[67]\\s+16\\.1833[78]\\s+33\\.7567")
  expect_manual_output_match(res, "\\(657 missing values generated\\)")
  expect_manual_output_match(res, "\\(657 real changes made\\)")
  expect_manual_output_match(res, "hexpwage\\s+2,000\\s+15\\.92511\\s+5\\.97933[67]\\s+2\\.492469\\s+32\\.45858")
  expect_manual_output_match(res, "wage0\\s+2,000\\s+15\\.90929\\s+12\\.27081\\s+0\\s+45\\.80979")
})

test_that("heckman postestimation: R oracle confirms OLS comparison and data summaries", {
  d <- as.data.frame(haven::read_dta(manual_data_path("womenwk")))
  obs <- d[!is.na(d$wage), ]
  fit <- lm(wage ~ education + age, data = obs)
  expect_equal(unname(coef(fit)),
               c(6.084875, 0.8965829, 0.1465739), tolerance = 5e-6)
  expect_equal(summary(fit)$r.squared, 0.2535, tolerance = 5e-5)
  expect_equal(summary(fit)$sigma, 5.452, tolerance = 5e-4)
  expect_equal(mean(d$wage, na.rm = TRUE), 23.69217, tolerance = 5e-6)
  expect_equal(mean(1 + 0.2 * d$age + d$education), 21.3256, tolerance = 5e-6)
  expect_equal(sd(1 + 0.2 * d$age + d$education), 3.797904, tolerance = 5e-6)
})
