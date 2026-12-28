# Stata 19 Customizable Tables and Collected Results Reference Manual — collect style cell
# https://www.stata.com/manuals/tablescollectstylecell.pdf
#
# Quick-start syntax:
#   . collect style cell result[_r_ci], cidelimiter(,)
#   . collect style cell result[_r_se _r_b], nformat(%8.2f)
# Example 5 (from Example 5 — Table of regression coefficients and confidence intervals):
#   . use https://www.stata-press.com/data/r19/nhanes2l
#   . collect create ex5
#   . collect _r_b _r_ci: regress bpsystol age weight i.region
#   . collect layout (colname) (result)
#   . collect style showbase off
#   . collect style cell, nformat(%5.2f)
#   . collect style cell result[_r_ci], sformat("[%s]") cidelimiter(", ")
#   . collect style cell border_block, border(right, pattern(nil))
#   . collect preview
# Prints Age (years) 0.64 [0.62, 0.66], Weight (kg) 0.41 [0.38, 0.43],
# MW -0.24 [-1.35, 0.87], S -0.62 [-1.72, 0.48], W -0.86 [-1.98, 0.26],
# Intercept 71.71 [69.54, 73.88].

test_that("collectstylecell: manual quick start formats coefficients and standard errors", {
  res <- run_manual_example(
    c(
      'use "nhanes2.dta", clear',
      "collect clear",
      "quietly: collect _r_b _r_se: regress bpsystol age weight",
      "collect layout (colname) (result[_r_b _r_se])",
      "collect style cell result[_r_se _r_b], nformat(%8.2f)",
      "collect preview"
    ),
    data = "nhanes2"
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "Coefficient\\s+Std\\. error")
  expect_manual_output_match(res, "Age \\(years\\)\\s+0\\.64\\s+0\\.01")
  expect_manual_output_match(res, "Weight \\(kg\\)\\s+0\\.41\\s+0\\.01")
  expect_manual_output_match(res, "Intercept\\s+71\\.27\\s+1\\.04")
})

test_that("collectstylecell: manual example 5 prints formatted coefficients and CIs", {
  res <- run_manual_example(
    c(
      'use "nhanes2l.dta", clear',
      "collect clear",
      "collect create ex5",
      "quietly: collect _r_b _r_ci: regress bpsystol age weight i.region",
      "collect layout (colname) (result)",
      "collect style showbase off",
      "collect style cell, nformat(%5.2f)",
      'collect style cell result[_r_ci], sformat("[%s]") cidelimiter(", ")',
      "collect style cell border_block, border(right, pattern(nil))",
      "collect preview"
    ),
    data = "nhanes2l"
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "Coefficient\\s+95% CI")
  expect_manual_output_match(res, "Age \\(years\\)\\s+0\\.64\\s+\\[0\\.62, 0\\.66\\]")
  expect_manual_output_match(res, "Weight \\(kg\\)\\s+0\\.41\\s+\\[0\\.38, 0\\.43\\]")
  expect_manual_output_match(res, "MW\\s+-0\\.24\\s+\\[-1\\.35, 0\\.87\\]")
  expect_manual_output_match(res, "S\\s+-0\\.62\\s+\\[-1\\.72, 0\\.48\\]")
  expect_manual_output_match(res, "W\\s+-0\\.86\\s+\\[-1\\.98, 0\\.26\\]")
  expect_manual_output_match(res, "Intercept\\s+71\\.71\\s+\\[69\\.54, 73\\.88\\]")
})

test_that("collectstylecell: R oracle confirms the example 5 model", {
  d <- manual_read_df("nhanes2l")
  fit <- summary(lm(bpsystol ~ age + weight + factor(region), data = d))
  expect_equal(unname(fit$coefficients["age", 1]), 0.6383029, tolerance = 1e-6)
  expect_equal(unname(fit$coefficients["weight", 1]), 0.4069294, tolerance = 1e-6)
  expect_equal(unname(fit$coefficients["(Intercept)", 1]), 71.70779, tolerance = 1e-5)
})
