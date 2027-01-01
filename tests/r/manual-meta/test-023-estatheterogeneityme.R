# Stata 19 Meta-Analysis Reference Manual — estat heterogeneity (me)
# https://www.stata.com/manuals/metaestatheterogeneityme.pdf

test_that("estat heterogeneity after meta meregress reports Cochran and Higgins-Thompson I2", {
  res <- run_manual_example(
    c(
      'use "schoolcal.dta", clear',
      "quietly meta meregress stdmdiff || district: || school:, essevariable(se)",
      'display "ALL"',
      "estat heterogeneity",
      'display "I2Q=" r(I2_Q)',
      'display "RL"',
      "estat heterogeneity, relevel(district)"
    ),
    data = "schoolcal"
  )

  expect_identical(res$status, 0L, info = res$output)

  a <- manual_section(res, "ALL", "RL")
  expect_manual_output_match(a, "I2 \\(%\\)\\s*=\\s*90\\.50")
  expect_manual_output_match(a, "I2 \\(%\\)\\s*=\\s*63\\.32")
  expect_manual_output_match(a, "I2 \\(%\\)\\s*=\\s*31\\.86")
  expect_manual_output_match(a, "I2 \\(%\\)\\s*=\\s*95\\.19")
  expect_manual_num_approx(res, "I2Q", 90.50, tol = 0.1)

  rl <- manual_section(res, "RL")
  expect_manual_output_match(rl, "district:")
  expect_manual_output_match(rl, "63\\.32")
})
