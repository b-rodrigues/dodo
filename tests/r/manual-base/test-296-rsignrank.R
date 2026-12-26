# Stata 19 Base Reference Manual — signrank
# https://www.stata.com/manuals/rsignrank.pdf

test_that("signrank Ex 1: Wilcoxon matched-pairs signed-rank test", {
  res <- run_manual_example(
    c(
      'use "fuel.dta", clear',
      "signrank mpg1 = mpg2"
    ),
    data = c("fuel")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "Wilcoxon\\s+signed-rank\\s+test")
  expect_manual_output_match(res, "Sign\\s+Obs\\s+Sum\\s+ranks\\s+Expected")
  expect_manual_output_match(res, "Positive\\s+3\\s+13\\.5\\s+38\\.5")
  expect_manual_output_match(res, "Negative\\s+8\\s+63\\.5\\s+38\\.5")
  expect_manual_output_match(res, "Zero\\s+1\\s+1\\s+1")
  expect_manual_output_match(res, "All\\s+12\\s+78\\s+78")
  expect_manual_output_match(res, "Unadjusted\\s+variance\\s+162\\.50")
  expect_manual_output_match(res, "Adjustment\\s+for\\s+ties\\s+-1\\.62")
  expect_manual_output_match(res, "Adjustment\\s+for\\s+zeros\\s+-0\\.25")
  expect_manual_output_match(res, "Adjusted\\s+variance\\s+160\\.62")
  expect_manual_output_match(res, "H0:\\s*mpg1\\s*=\\s*mpg2")
  expect_manual_output_match(res, "z\\s*=\\s*-1\\.973")
  expect_manual_output_match(res, "Prob\\s+>\\s+\\|z\\|\\s*=\\s*0\\.0485")
  expect_manual_output_match(res, "Exact\\s+prob\\s*=\\s*0\\.0479")
})

test_that("signrank Ex 2: signtest of matched pairs", {
  res <- run_manual_example(
    c(
      'use "fuel.dta", clear',
      "signtest mpg1 = mpg2"
    ),
    data = c("fuel")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "Sign\\s+test")
  expect_manual_output_match(res, "Sign\\s+Observed\\s+Expected")
  expect_manual_output_match(res, "Positive\\s+3\\s+5\\.5")
  expect_manual_output_match(res, "Negative\\s+8\\s+5\\.5")
  expect_manual_output_match(res, "Zero\\s+1\\s+1")
  expect_manual_output_match(res, "All\\s+12\\s+12")
  expect_manual_output_match(res, "One-sided\\s+tests:")
  expect_manual_output_match(res, "H0:\\s*median\\s+of\\s+mpg1\\s*-\\s*mpg2\\s*=\\s*0\\s+vs\\.")
  expect_manual_output_match(res, "Ha:\\s*median\\s+of\\s+mpg1\\s*-\\s*mpg2\\s*>\\s*0")
  expect_manual_output_match(res, "Pr\\(#positive\\s*>=\\s*3\\)\\s*=")
  expect_manual_output_match(res, "Binomial\\(n\\s*=\\s*11,\\s*x\\s*>=\\s*3,\\s*p\\s*=\\s*0\\.5\\)\\s*=\\s*0\\.9673")
  expect_manual_output_match(res, "Ha:\\s*median\\s+of\\s+mpg1\\s*-\\s*mpg2\\s*<\\s*0")
  expect_manual_output_match(res, "Pr\\(#negative\\s*>=\\s*8\\)\\s*=")
  expect_manual_output_match(res, "Binomial\\(n\\s*=\\s*11,\\s*x\\s*>=\\s*8,\\s*p\\s*=\\s*0\\.5\\)\\s*=\\s*0\\.1133")
  expect_manual_output_match(res, "Two-sided\\s+test:")
  expect_manual_output_match(res, "Ha:\\s*median\\s+of\\s+mpg1\\s*-\\s*mpg2\\s*!=\\s*0")
  expect_manual_output_match(res, "Pr\\(#positive\\s*>=\\s*8\\s+or\\s+#negative\\s*>=\\s*8\\)\\s*=")
  expect_manual_output_match(res, "min\\(1,\\s*2\\*Binomial\\(n\\s*=\\s*11,\\s*x\\s*>=\\s*8,\\s*p\\s*=\\s*0\\.5\\)\\)\\s*=\\s*0\\.2266")
})
