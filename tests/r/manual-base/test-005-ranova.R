# Stata 19 Base Reference Manual — anova
# https://www.stata.com/manuals/ranova.pdf
#
# Example 1: One-way ANOVA on the apple tree experiment.
# Data printed in the manual:
#   treatment: 1,1,1, 2,2,2, 3,3, 4,4
#   weight:    117.5,113.8,104.4, 48.9,50.4,58.9, 70.4,86.9, 87.7,67.3
#
# The manual runs `anova weight treatment` and reports:
#   Number of obs = 10, R-squared = 0.9147, Adj R-squared = 0.8721,
#   Root MSE = 9.07002
#   Model/treatment: Partial SS 5295.5443, df 3, MS 1765.1814,
#                    F 21.46, Prob>F 0.0013
#   Residual:        Partial SS 493.59167, df 6, MS 82.265278
#   Total:           Partial SS 5789.136, df 9, MS 643.23733

manual_apple_df <- function() {
  data.frame(
    treatment = c(1, 1, 1, 2, 2, 2, 3, 3, 4, 4),
    weight = c(117.5, 113.8, 104.4, 48.9, 50.4, 58.9, 70.4, 86.9, 87.7, 67.3)
  )
}

test_that("anova: manual example 1 one-way ANOVA table and stored results", {
  res <- run_do_string(
    c(
      'use "apple.dta", clear',
      "anova weight treatment",
      'display "E_N=" e(N)',
      'display "E_MSS=" e(mss)',
      'display "E_RSS=" e(rss)',
      'display "E_DFM=" e(df_m)',
      'display "E_DFR=" e(df_r)',
      'display "E_R2=" e(r2)',
      'display "E_R2A=" e(r2_a)',
      'display "E_RMSE=" e(rmse)',
      'display "E_F=" e(F)'
    ),
    input_df = manual_apple_df(),
    input_name = "apple.dta",
    quiet = FALSE
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)

  # Printed table values from Example 1.
  expect_manual_output_match(res, "Number of obs\\s*=\\s*10")
  expect_manual_output_match(res, "R-squared\\s*=\\s*0\\.9147")
  expect_manual_output_match(res, "Adj R-squared\\s*=\\s*0\\.8721")
  expect_manual_output_match(res, "Root MSE\\s*=\\s*9\\.07002")
  expect_manual_output_match(res, "Model\\s+5295\\.5443\\s+3\\s+1765\\.1814\\s+21\\.46\\s+0\\.0013")
  expect_manual_output_match(res, "treatment\\s+5295\\.5443\\s+3\\s+1765\\.1814\\s+21\\.46\\s+0\\.0013")
  expect_manual_output_match(res, "Residual\\s+493\\.59167\\s+6\\s+82\\.265278")
  expect_manual_output_match(res, "Total\\s+5789\\.136\\s+9\\s+643\\.23733")

  # Stored e() results documented in the entry's "Stored results" section.
  expect_equal(manual_num(res, "E_N"), 10)
  expect_equal(manual_num(res, "E_MSS"), 5295.5443, tolerance = 1e-4)
  expect_equal(manual_num(res, "E_RSS"), 493.59167, tolerance = 1e-5)
  expect_equal(manual_num(res, "E_DFM"), 3)
  expect_equal(manual_num(res, "E_DFR"), 6)
  expect_equal(manual_num(res, "E_R2"), 0.9147, tolerance = 1e-4)
  expect_equal(manual_num(res, "E_R2A"), 0.8721, tolerance = 1e-4)
  expect_equal(manual_num(res, "E_RMSE"), 9.07002, tolerance = 1e-5)
  expect_equal(manual_num(res, "E_F"), 21.46, tolerance = 5e-3)
})

test_that("anova: R oracle matches manual example 1 one-way ANOVA", {
  apple <- manual_apple_df()
  fit <- lm(weight ~ factor(treatment), data = apple)
  a <- anova(fit)
  s <- summary(fit)

  expect_equal(sum(!is.na(apple$weight)), 10)
  expect_equal(a[["Df"]][1], 3)
  expect_equal(a[["Df"]][2], 6)
  expect_equal(a[["Sum Sq"]][1], 5295.5443, tolerance = 1e-4)
  expect_equal(a[["Sum Sq"]][2], 493.59167, tolerance = 1e-5)
  expect_equal(a[["Sum Sq"]][1] + a[["Sum Sq"]][2], 5789.136, tolerance = 1e-3)
  expect_equal(a[["Mean Sq"]][1], 1765.1814, tolerance = 1e-4)
  expect_equal(a[["Mean Sq"]][2], 82.265278, tolerance = 1e-5)
  expect_equal(a[["F value"]][1], 21.46, tolerance = 5e-3)
  expect_equal(a[["Pr(>F)"]][1], 0.0013, tolerance = 1e-4)
  expect_equal(s$r.squared, 0.9147, tolerance = 1e-4)
  expect_equal(s$adj.r.squared, 0.8721, tolerance = 1e-4)
  expect_equal(s$sigma, 9.07002, tolerance = 1e-5)
})
