# Stata 19 Customizable Tables and Collected Results Reference Manual — collect get
# https://www.stata.com/manuals/tablescollectget.pdf
#
# The entry specifies that collect: and collect get are equivalent for consuming
# command results. The collect layout entry prints the resulting table for
# nhanes2 regress bpsystol age weight:
#                     Coefficient Std. error
#   Age (years)         .6379892    .0111315
#   Weight (kg)         .4069041    .0124786
#   Intercept           71.27096    1.041742

test_that("collectget: collect get e() after regress matches manual layout", {
  res <- run_manual_example(
    c(
      'use "nhanes2.dta", clear',
      "collect clear",
      "regress bpsystol age weight",
      "collect get e()",
      "collect get _r_b _r_se",
      "collect layout (colname) (result)"
    ),
    data = "nhanes2"
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "Coefficient\\s+Std\\. error")
  expect_manual_output_match(res, "Age \\(years\\)\\s+\\.6379892\\s+\\.0111315")
  expect_manual_output_match(res, "Weight \\(kg\\)\\s+\\.4069041\\s+\\.0124786")
  expect_manual_output_match(res, "Intercept\\s+71\\.27096\\s+1\\.041742")
})

test_that("collectget: collect prefix with explicit automatic levels is equivalent", {
  res <- run_manual_example(
    c(
      'use "nhanes2.dta", clear',
      "collect clear",
      "quietly: collect _r_b _r_se: regress bpsystol age weight",
      "collect layout (colname) (result)"
    ),
    data = "nhanes2"
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "Age \\(years\\)\\s+\\.6379892\\s+\\.0111315")
  expect_manual_output_match(res, "Weight \\(kg\\)\\s+\\.4069041\\s+\\.0124786")
  expect_manual_output_match(res, "Intercept\\s+71\\.27096\\s+1\\.041742")
})

test_that("collectget: R oracle reproduces the OLS coefficients and standard errors", {
  d <- manual_read_df("nhanes2")
  fit <- summary(lm(bpsystol ~ age + weight, data = d))
  coefs <- fit$coefficients
  expect_equal(unname(coefs[, 1]), c(71.27096, 0.6379892, 0.4069041), tolerance = 1e-6)
  expect_equal(unname(coefs[, 2]), c(1.041742, 0.0111315, 0.0124786), tolerance = 1e-6)
})
