# Stata 19 Base Reference Manual — signrank
# https://www.stata.com/manuals/rsignrank.pdf
#
#   use "fuel.dta", clear
#   signrank mpg1 = mpg2

test_that("signrank: manual example output", {
  res <- run_manual_example(
    c(
      'use "fuel.dta", clear',
      "signrank mpg1 = mpg2"
    ),
    data = c("fuel")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "Positive\\s+3\\s+13\\.5\\s+38\\.5")
  expect_manual_output_match(res, "Negative\\s+8\\s+63\\.5\\s+38\\.5")
  expect_manual_output_match(res, "Zero\\s+1\\s+1\\s+1")
  expect_manual_output_match(res, "All\\s+12\\s+78\\s+78")
  expect_manual_output_match(res, "Unadjusted\\s+variance\\s+162\\.50")
  expect_manual_output_match(res, "Adjustment\\s+for\\s+ties\\s+-1\\.62")
  expect_manual_output_match(res, "Adjustment\\s+for\\s+zeros\\s+-0\\.25")
  expect_manual_output_match(res, "Adjusted\\s+variance\\s+160\\.62")
  expect_manual_output_match(res, "z\\s*=\\s*-1\\.973")
  expect_manual_output_match(res, "Prob\\s+>\\s+\\|z\\|\\s*=\\s*0\\.0485")
  expect_manual_output_match(res, "Exact\\s+prob\\s*=\\s*0\\.0479")
})
