# Stata 19 Customizable Tables and Collected Results Reference Manual — Example 5
# https://www.stata.com/manuals/tablesexample5.pdf
#
# Example 5: Table of regression coefficients and confidence intervals.
# Uses nhanes2l with collect _r_b _r_ci: regress, showbase, formatting, stars.

test_that("tablesexample5: regression coefficients and confidence intervals table", {
  res <- run_manual_example(
    c(
      'use "nhanes2l.dta", clear',
      "collect create ex5",
      "collect _r_b _r_ci: regress bpsystol age weight i.region",
      "collect layout (colname) (result)",
      "collect style showbase off",
      "collect preview",
      "collect style cell, nformat(%5.2f)",
      'collect style cell result[_r_ci], sformat("[%s]") cidelimiter(", ")',
      "collect style cell border_block, border(right, pattern(nil))",
      "collect preview",
      'collect stars _r_p 0.01 "***" 0.05 "** " 0.1 "*  " 1 "   ", attach(_r_b)',
      'collect notes : "*** p<.01, ** p<.05, * p<.1"',
      "collect preview"
    ),
    data = "nhanes2l"
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "R-squared\\s+=\\s+0\\.3033")
  expect_manual_output_match(res, "Root MSE\\s+=\\s+19\\.481")
  expect_manual_output_match(res, "weight\\s+\\.4069294\\s+\\.0124796\\s+32\\.61\\s+0\\.000")
  expect_manual_output_match(res, "Coefficient\\s+95% CI")
  expect_manual_output_match(res, "Age \\(years\\)\\s+\\.6383029\\s+\\.6164668\\s+\\.6601389")
  expect_manual_output_match(res, "Weight \\(kg\\)\\s+\\.4069294\\s+\\.382467\\s+\\.4313917")
  expect_manual_output_match(res, "NE\\s+0")
  expect_manual_output_match(res, "MW\\s+-0?\\.2397311\\s+-1\\.345286\\s+\\.8658237")
  expect_manual_output_match(res, "S\\s+-0?\\.6187414\\s+-1\\.717348\\s+\\.4798654")
  expect_manual_output_match(res, "W\\s+-0?\\.8617777\\s+-1\\.98006\\s+\\.2565047")
  expect_manual_output_match(res, "Intercept\\s+71\\.70779\\s+69\\.53642\\s+73\\.87916")

  expect_manual_output_match(res, "Age \\(years\\)\\s+0\\.64\\s+\\[0\\.62, 0\\.66\\]")
  expect_manual_output_match(res, "Weight \\(kg\\)\\s+0\\.41\\s+\\[0\\.38, 0\\.43\\]")
  expect_manual_output_match(res, "MW\\s+-0\\.24\\s+\\[-1\\.35, 0\\.87\\]")
  expect_manual_output_match(res, "S\\s+-0\\.62\\s+\\[-1\\.72, 0\\.48\\]")
  expect_manual_output_match(res, "W\\s+-0\\.86\\s+\\[-1\\.98, 0\\.26\\]")
  expect_manual_output_match(res, "Intercept\\s+71\\.71\\s+\\[69\\.54, 73\\.88\\]")

  expect_manual_output_match(res, "Age \\(years\\)\\s+0\\.64\\*\\*\\*\\s+\\[0\\.62, 0\\.66\\]")
  expect_manual_output_match(res, "Weight \\(kg\\)\\s+0\\.41\\*\\*\\*\\s+\\[0\\.38, 0\\.43\\]")
  expect_manual_output_match(res, "MW\\s+-0\\.24\\s+\\[-1\\.35, 0\\.87\\]")
  expect_manual_output_match(res, "S\\s+-0\\.62\\s+\\[-1\\.72, 0\\.48\\]")
  expect_manual_output_match(res, "W\\s+-0\\.86\\s+\\[-1\\.98, 0\\.26\\]")
  expect_manual_output_match(res, "Intercept\\s+71\\.71\\*\\*\\*\\s+\\[69\\.54, 73\\.88\\]")
  expect_manual_output_match(res, "\\*\\*\\* p<\\.01, \\*\\* p<\\.05, \\* p<\\.1")
})

test_that("tablesexample5: R oracle reproduces regression coefficients and CIs", {
  d <- manual_read_df("nhanes2l")
  fit <- stats::lm(bpsystol ~ age + weight + factor(region), data = d)

  expected_coef <- c(
    `(Intercept)` = 71.7077944,
    age = 0.6383029,
    weight = 0.4069294,
    `factor(region)2` = -0.2397311,
    `factor(region)3` = -0.6187414,
    `factor(region)4` = -0.8617777
  )
  expect_equal(unname(stats::coef(fit)), unname(expected_coef), tolerance = 1e-6)

  expected_ci <- matrix(
    c(
      69.5364246, 73.8791642,
      0.6164668, 0.6601389,
      0.3824670, 0.4313917,
      -1.3452858, 0.8658237,
      -1.7173482, 0.4798654,
      -1.9800601, 0.2565047
    ),
    ncol = 2, byrow = TRUE
  )
  expect_equal(unname(stats::confint(fit)), expected_ci, tolerance = 1e-6)
})
