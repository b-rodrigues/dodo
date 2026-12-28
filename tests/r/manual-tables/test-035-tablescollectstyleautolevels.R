# Stata 19 Customizable Tables and Collected Results Reference Manual — collect style autolevels
# https://www.stata.com/manuals/tablescollectstyleautolevels.pdf
#
# Quick-start syntax:
#   . collect style autolevels result _r_b _r_se
#   . collect style autolevels result mu_1 mu_2 p, clear
#   . collect style autolevels result, clear
# Remarks example:
#   . collect: regress y x1 x2
#   . collect style autolevels result _r_b _r_ci
#   . collect layout (colname) (result)
# Stored results: s(collection), s(dimname), s(levels).

test_that("collectstyleautolevels: manual example limits automatic levels", {
  res <- run_manual_example(
    c(
      'use "nhanes2.dta", clear',
      "collect clear",
      "quietly: collect: regress bpsystol age weight",
      "collect style autolevels result _r_b _r_se",
      'display "COLL=" s(collection)',
      'display "DIM=" s(dimname)',
      'display "LEVELS=" s(levels)',
      "collect layout (colname) (result)"
    ),
    data = "nhanes2"
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_equal(manual_tag(res, "COLL"), "default")
  expect_equal(manual_tag(res, "DIM"), "result")
  expect_equal(manual_tag(res, "LEVELS"), "_r_b _r_se")
  expect_manual_output_match(res, "Coefficient\\s+Std\\. error")
  expect_manual_output_match(res, "Age \\(years\\)\\s+\\.6379892\\s+\\.0111315")
  expect_manual_output_match(res, "Weight \\(kg\\)\\s+\\.4069041\\s+\\.0124786")
  expect_manual_output_match(res, "Intercept\\s+71\\.27096\\s+1\\.041742")
  expect_manual_output_no_match(res, "95% CI")
})

test_that("collectstyleautolevels: clear restores all levels of the dimension", {
  res <- run_manual_example(
    c(
      'use "nhanes2.dta", clear',
      "collect clear",
      "quietly: collect: regress bpsystol age weight",
      "collect style autolevels result _r_b _r_se",
      "collect style autolevels result mu_1 mu_2 p, clear",
      "collect style autolevels result, clear",
      "collect layout (colname) (result)"
    ),
    data = "nhanes2"
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "Coefficient")
  expect_manual_output_match(res, "Std\\. error")
  expect_manual_output_match(res, "95% CI")
  expect_manual_output_match(res, "p-value")
  expect_manual_output_match(res, "Age \\(years\\)\\s+\\.6379892")
})

test_that("collectstyleautolevels: manual remarks collect-prefix and collect get variants", {
  res <- run_manual_example(
    c(
      'use "nhanes2.dta", clear',
      "collect clear",
      "collect _r_b _r_ci: regress bpsystol age weight",
      "collect style autolevels result _r_b _r_ci",
      'display "LEVELS=" s(levels)',
      "collect layout (colname) (result)",
      "collect clear",
      "regress bpsystol age weight",
      "collect get _r_b _r_ci",
      "collect layout (colname) (result)",
      "collect clear",
      "collect: regress bpsystol age weight",
      "collect layout (colname) (result)",
      "collect layout (colname) (result[_r_b _r_ci])",
      "collect style autolevels result _r_b _r_ci",
      "collect layout (colname) (result)"
    ),
    data = "nhanes2"
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_equal(manual_tag(res, "LEVELS"), "_r_b _r_ci")
  expect_manual_output_match(res, "Coefficient\\s+95% CI")
  expect_manual_output_match(res, "Weight \\(kg\\)\\s+\\.4069041\\s+\\.3824435\\s+\\.4313646")
  expect_manual_output_match(res, "Intercept\\s+71\\.27096\\s+69\\.22894\\s+73\\.31297")
  # Exact nhanes2 regression 95% CI bounds for age (matches tablesintro2 and R's confint()),
  # rather than the .6156088 / .6603697 figures from the earlier test draft.
  expect_manual_output_match(res, "Age \\(years\\)\\s+\\.6379892\\s+\\.6161692\\s+\\.6598091")
})

test_that("collectstyleautolevels: R oracle confirms the regression statistics", {
  d <- manual_read_df("nhanes2")
  fit_lm <- lm(bpsystol ~ age + weight, data = d)
  fit <- summary(fit_lm)
  expect_equal(unname(fit$coefficients[c("age", "weight", "(Intercept)"), 1]),
               c(0.6379892, 0.4069041, 71.27096), tolerance = 1e-6)
  expect_equal(unname(fit$coefficients[c("age", "weight", "(Intercept)"), 2]),
               c(0.0111315, 0.0124786, 1.041742), tolerance = 1e-6)
  ci <- confint(fit_lm)
  expect_equal(unname(ci["age", ]), c(0.6161692, 0.6598091), tolerance = 1e-6)
  expect_equal(unname(ci["weight", ]), c(0.3824435, 0.4313646), tolerance = 1e-6)
  expect_equal(unname(ci["(Intercept)", ]), c(69.22894, 73.31297), tolerance = 1e-5)
})
