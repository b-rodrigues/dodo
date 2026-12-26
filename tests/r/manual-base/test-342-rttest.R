# Stata 19 Base Reference Manual — ttest
# https://www.stata.com/manuals/rttest.pdf
#
# Covers all 7 examples (10 substantive commands):
#   Ex 1: ttest mpg==20 (auto.dta)
#   Ex 2: ttest mpg, by(treated) / welch (fuel3.dta)
#   Ex 3: ttest mpg1==mpg2, unpaired (fuel.dta)
#   Ex 4: ttest mpg1==mpg2 (paired, fuel.dta)
#   Ex 5: oneway medage region / if / ttest medage if region==1 | region==4, by(region) (census.dta)
#   Ex 6: ttesti 24 62.6 15.8 75
#   Ex 7: ttesti 20 20 5 32 15 4

test_that("ttest: example 1 one-sample t test", {
  res <- run_manual_example(
    c(
      'use "auto.dta", clear',
      "ttest mpg==20"
    )
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "One-sample t test")
  expect_manual_row_approx(res, "^\\s*mpg\\s+", c(74, 21.2973, 0.6725511, 5.785503, 19.9569, 22.63769), tol = 1e-5)
  expect_manual_output_match(res, "\\bt\\s*=\\s*1\\.9289")
  expect_manual_output_match(res, "Degrees of freedom\\s*=\\s*73")
  expect_manual_output_match(res, "Pr\\(T < t\\)\\s*=\\s*0\\.9712")
  expect_manual_output_match(res, "Pr\\(\\|T\\| > \\|t\\|\\)\\s*=\\s*0\\.0576")
  expect_manual_output_match(res, "Pr\\(T > t\\)\\s*=\\s*0\\.0288")
})

test_that("ttest: example 2 two-sample by group (equal and Welch)", {
  res <- run_manual_example(
    c(
      'use "fuel3.dta", clear',
      "ttest mpg, by(treated)",
      "ttest mpg, by(treated) welch"
    ),
    data = c("fuel3")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "Two-sample t test with equal variances")
  expect_manual_row_approx(res, "^\\s*0\\s+", c(12, 21, 0.7881701, 2.730301, 19.26525, 22.73475), tol = 1e-5)
  expect_manual_row_approx(res, "^\\s*1\\s+", c(12, 22.75, 0.9384465, 3.250874, 20.68449, 24.81551), tol = 1e-5)
  expect_manual_row_approx(res, "^\\s*Combined\\s+", c(24, 21.875, 0.6264476, 3.068954, 20.57909, 23.17091), tol = 1e-5)
  expect_manual_row_approx(res, "^\\s*diff\\s+", c(-1.75, 1.225518, -4.291568, 0.7915684), tol = 1e-5)
  expect_manual_output_match(res, "\\bt\\s*=\\s*-1\\.4280")
  expect_manual_output_match(res, "Degrees of freedom\\s*=\\s*22")
  expect_manual_output_match(res, "Pr\\(T < t\\)\\s*=\\s*0\\.0837")
  expect_manual_output_match(res, "Pr\\(\\|T\\| > \\|t\\|\\)\\s*=\\s*0\\.1673")
  expect_manual_output_match(res, "Pr\\(T > t\\)\\s*=\\s*0\\.9163")

  expect_manual_output_match(res, "Two-sample t test with unequal variances")
  expect_manual_row_approx(res, "^\\s*diff\\s+", c(-1.75, 1.225518, -4.28369, 0.7836902), tol = 1e-5)
  expect_manual_output_match(res, "Welch.?s degrees of freedom\\s*=\\s*23\\.2465")
  expect_manual_output_match(res, "Pr\\(T < t\\)\\s*=\\s*0\\.0833")
  expect_manual_output_match(res, "Pr\\(\\|T\\| > \\|t\\|\\)\\s*=\\s*0\\.1666")
  expect_manual_output_match(res, "Pr\\(T > t\\)\\s*=\\s*0\\.9167")
})

test_that("ttest: examples 3 and 4 unpaired and paired variable comparison", {
  res <- run_manual_example(
    c(
      'use "fuel.dta", clear',
      "ttest mpg1==mpg2, unpaired",
      "ttest mpg1==mpg2"
    ),
    data = c("fuel")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "Two-sample t test with equal variances")
  expect_manual_output_match(res, "Degrees of freedom\\s*=\\s*22")
  expect_manual_output_match(res, "Pr\\(\\|T\\| > \\|t\\|\\)\\s*=\\s*0\\.1673")

  expect_manual_output_match(res, "Paired t test")
  expect_manual_row_approx(res, "^\\s*diff\\s+", c(12, -1.75, 0.7797144, 2.70101, -3.46614, -0.0338602), tol = 1e-5)
  expect_manual_output_match(res, "\\bt\\s*=\\s*-2\\.2444")
  expect_manual_output_match(res, "Degrees of freedom\\s*=\\s*11")
  expect_manual_output_match(res, "Pr\\(T < t\\)\\s*=\\s*0\\.0232")
  expect_manual_output_match(res, "Pr\\(\\|T\\| > \\|t\\|\\)\\s*=\\s*0\\.0463")
  expect_manual_output_match(res, "Pr\\(T > t\\)\\s*=\\s*0\\.9768")
})

test_that("ttest: example 5 comparison with oneway ANOVA", {
  res <- run_manual_example(
    c(
      'use "census.dta", clear',
      "oneway medage region",
      "oneway medage region if region==1 | region==4",
      "ttest medage if region==1 | region==4, by(region)"
    ),
    data = c("census")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_row_approx(res, "Between groups\\s+", c(46.3961903, 3, 15.4653968, 7.56, 0.0003), tol = 1e-3)
  expect_manual_row_approx(res, "Between groups\\s+", c(46.241247, 1, 46.241247, 20.02, 0.0002), tol = 1e-3)
  expect_manual_row_approx(res, "^\\s*(NE|1)\\s+", c(9, 31.23333, 0.3411581, 1.023474, 30.44662, 32.02005), tol = 1e-4)
  expect_manual_row_approx(res, "^\\s*(West|4)\\s+", c(13, 28.28462, 0.4923577, 1.775221, 27.21186, 29.35737), tol = 1e-4)
  expect_manual_row_approx(res, "^\\s*diff\\s+", c(2.948718, 0.6590372, 1.57399, 4.323445), tol = 1e-4)
  expect_manual_output_match(res, "\\bt\\s*=\\s*4\\.4743")
  expect_manual_output_match(res, "Degrees of freedom\\s*=\\s*20")
  expect_manual_output_match(res, "Pr\\(\\|T\\| > \\|t\\|\\)\\s*=\\s*0\\.0002")
})

test_that("ttest: examples 6 and 7 immediate form ttesti", {
  res <- run_manual_example(
    c(
      "ttesti 24 62.6 15.8 75",
      "ttesti 20 20 5       32 15 4"
    )
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_row_approx(res, "^\\s*x\\s+", c(24, 62.6, 3.225161, 15.8, 55.92825, 69.27175), tol = 1e-4)
  expect_manual_output_match(res, "\\bt\\s*=\\s*-3\\.8448")
  expect_manual_output_match(res, "Degrees of freedom\\s*=\\s*23")
  expect_manual_output_match(res, "Pr\\(T < t\\)\\s*=\\s*0\\.0004")
  expect_manual_output_match(res, "Pr\\(\\|T\\| > \\|t\\|\\)\\s*=\\s*0\\.0008")
  expect_manual_output_match(res, "Pr\\(T > t\\)\\s*=\\s*0\\.9996")

  expect_manual_row_approx(res, "^\\s*x\\s+", c(20, 20, 1.118034, 5, 17.65993, 22.34007), tol = 1e-4)
  expect_manual_row_approx(res, "^\\s*y\\s+", c(32, 15, 0.7071068, 4, 13.55785, 16.44215), tol = 1e-4)
  expect_manual_row_approx(res, "^\\s*Combined\\s+", c(52, 16.92308, 0.6943785, 5.007235, 15.52905, 18.3171), tol = 1e-4)
  expect_manual_row_approx(res, "^\\s*diff\\s+", c(5, 1.256135, 2.476979, 7.523021), tol = 1e-4)
  expect_manual_output_match(res, "\\bt\\s*=\\s*3\\.9805")
  expect_manual_output_match(res, "Degrees of freedom\\s*=\\s*50")
  expect_manual_output_match(res, "Pr\\(\\|T\\| > \\|t\\|\\)\\s*=\\s*0\\.0002")
})
