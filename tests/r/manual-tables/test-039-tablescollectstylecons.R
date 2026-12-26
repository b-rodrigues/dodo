# Stata 19 Customizable Tables and Collected Results Reference Manual — collect style cons
# https://www.stata.com/manuals/tablescollectstyle_cons.pdf
#
# Remarks example:
#   . use https://www.stata-press.com/data/r19/nhanes2
#   . quietly: collect _r_b: regress bpsystol bmi
#   . collect layout (colname) (result)
# Prints Body mass index (BMI) then Intercept.
#   . collect style _cons first
#   . collect preview
# Prints:
#                     Coefficient
#   Intercept              88.56855
#   Body mass index (BMI)  1.656894
# Stored result: s(collection).

test_that("collectstylecons: manual example defaults to intercept last and moves it first", {
  res <- run_manual_example(
    c(
      'use "nhanes2.dta", clear',
      "collect clear",
      "quietly: collect _r_b: regress bpsystol bmi",
      "collect layout (colname) (result)",
      "collect style _cons first",
      "collect preview",
      'display "COLL=" s(collection)'
    ),
    data = "nhanes2"
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_equal(manual_tag(res, "COLL"), "default")
  expect_manual_output_match(res, "Body mass index \\(BMI\\)\\s+1\\.656894")
  expect_manual_output_match(res, "Intercept\\s+88\\.56855")
  expect_manual_output_order(res, c("Body mass index \\(BMI\\)\\s+1\\.656894",
                                    "Intercept\\s+88\\.56855"))
})

test_that("collectstylecons: first places the intercept before covariates", {
  res <- run_manual_example(
    c(
      'use "nhanes2.dta", clear',
      "collect clear",
      "quietly: collect _r_b: regress bpsystol bmi",
      "collect style _cons first",
      "collect layout (colname) (result)"
    ),
    data = "nhanes2"
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_order(res, c("Intercept\\s+88\\.56855",
                                    "Body mass index \\(BMI\\)\\s+1\\.656894"))
})

test_that("collectstylecons: last keeps the intercept after covariates", {
  res <- run_manual_example(
    c(
      'use "nhanes2.dta", clear',
      "collect clear",
      "quietly: collect _r_b: regress bpsystol bmi",
      "collect style _cons last",
      "collect layout (colname) (result)"
    ),
    data = "nhanes2"
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_order(res, c("Body mass index \\(BMI\\)\\s+1\\.656894",
                                    "Intercept\\s+88\\.56855"))
})

test_that("collectstylecons: R oracle confirms the regression coefficients", {
  d <- manual_read_df("nhanes2")
  fit <- summary(lm(bpsystol ~ bmi, data = d))
  expect_equal(unname(fit$coefficients[c("bmi", "(Intercept)"), 1]),
               c(1.656894, 88.56855), tolerance = 1e-5)
})
