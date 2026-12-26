# Stata 19 Customizable Tables and Collected Results Reference Manual — collect layout
# https://www.stata.com/manuals/tablescollectlayout.pdf
#
# Remarks example:
#   . use https://www.stata-press.com/data/r19/nhanes2
#   . quietly: collect: regress bpsystol age weight
#   . collect layout (colname) (result[_r_b _r_se])
#   . collect: quietly: regress bpsystol age weight c.age#c.weight
#   . collect layout (colname#result[_r_b _r_se]) (cmdset)
#   . collect layout (colname) (result[_r_b _r_se]) (cmdset)
# The final layout creates two tables, 3 x 2 and 4 x 2. Stored results include
# s(rows), s(columns), s(tables), and s(k tables).

test_that("collectlayout: manual example lays out one and then multiple tables", {
  res <- run_manual_example(
    c(
      'use "nhanes2.dta", clear',
      "collect clear",
      "quietly: collect: regress bpsystol age weight",
      "collect dims",
      "collect layout (colname) (result)",
      "collect layout (colname) (result[_r_b _r_se])",
      'display "ROWS=" s(rows)',
      'display "COLS=" s(columns)',
      'display "KTABLES=" s(k tables)',
      "collect: quietly: regress bpsystol age weight c.age#c.weight",
      "collect layout (colname#result[_r_b _r_se]) (cmdset)",
      "collect layout (colname) (result[_r_b _r_se]) (cmdset)",
      'display "ROWS2=" s(rows)',
      'display "COLS2=" s(columns)',
      'display "TABLES=" s(tables)',
      'display "KTABLES2=" s(k tables)'
    ),
    data = "nhanes2"
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "Dimension\\s+No\\. levels")
  expect_manual_output_match(res, "Rows: colname")
  expect_manual_output_match(res, "Columns: result\\[_r_b _r_se\\]")
  expect_equal(manual_tag(res, "ROWS"), "colname")
  expect_equal(manual_tag(res, "COLS"), "result[_r_b _r_se]")
  expect_equal(manual_tag(res, "KTABLES"), "1")
  expect_equal(manual_tag(res, "TABLES"), "cmdset")
  expect_equal(manual_tag(res, "KTABLES2"), "2")

  expect_manual_output_match(res, "Age \\(years\\)\\s+\\.6379892\\s+\\.0111315")
  expect_manual_output_match(res, "Weight \\(kg\\)\\s+\\.4069041\\s+\\.0124786")
  expect_manual_output_match(res, "Intercept\\s+71\\.27096\\s+1\\.041742")
  expect_manual_output_match(res, "Age \\(years\\)\\s+\\.8898576\\s+\\.0536198")
  expect_manual_output_match(res, "Weight \\(kg\\)\\s+\\.5733109\\s+\\.0368295")
  expect_manual_output_match(res, "Age \\(years\\) # Weight \\(kg\\)\\s+-?\\.003581\\s+\\.0007458")
  expect_manual_output_match(res, "Intercept\\s+59\\.60983\\s+2\\.64211")
  expect_manual_output_match(res, "Table 1: 3 x 2")
  expect_manual_output_match(res, "Table 2: 4 x 2")
})

test_that("collectlayout: R oracle confirms coefficients and standard errors", {
  d <- manual_read_df("nhanes2")
  fit1 <- summary(lm(bpsystol ~ age + weight, data = d))
  expect_equal(unname(fit1$coefficients[c("age", "weight", "(Intercept)"), 1]),
               c(0.6379892, 0.4069041, 71.27096), tolerance = 1e-6)
  expect_equal(unname(fit1$coefficients[c("age", "weight", "(Intercept)"), 2]),
               c(0.0111315, 0.0124786, 1.041742), tolerance = 1e-6)

  fit2 <- summary(lm(bpsystol ~ age + weight + age:weight, data = d))
  expect_equal(unname(fit2$coefficients[c("age", "weight", "age:weight", "(Intercept)"), 1]),
               c(0.8898576, 0.5733109, -0.003581, 59.60983), tolerance = 1e-5)
  expect_equal(unname(fit2$coefficients[c("age", "weight", "age:weight", "(Intercept)"), 2]),
               c(0.0536198, 0.0368295, 0.0007458, 2.64211), tolerance = 1e-6)
})
